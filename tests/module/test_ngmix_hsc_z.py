"""The HSC z band as a second band of the ngmix fit (HSC_Z_DIR)."""

import pickle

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
        psf_wrong=np.zeros((N, N), bool),
    )
    return stamp, z


def _fit(stamp):
    rng = np.random.RandomState(11)
    prior = sp_ngmix.get_prior(0.187, rng)
    return sp_ngmix.do_ngmix_metacal(
        stamp, prior, rng, weight_source="exposure_weight"
    )


def test_joint_fit_has_two_fluxes_and_the_z_psf():
    stamp, z = _stamp_and_z()
    stamp.hsc = {"z": z}
    res, psf, _ = _fit(stamp)
    for t in sp_ngmix.METACAL_TYPES:
        assert res[t]["flags"] == 0
        assert res[t]["flux_z"] > 0
        assert res[t]["hsc_z"] == 1
        assert res[t]["s2n"] > 1.1 * res[t]["s2n_r"]
    assert "z" in stamp.hsc_psf
    assert stamp.hsc_psf["z"]["orig"]["n_epoch"] == 1
    assert psf["n_epoch"] == 3


def test_without_z_the_fit_is_r_only():
    stamp, _ = _stamp_and_z()
    res, psf, _ = _fit(stamp)
    assert np.ndim(res["noshear"]["flux"]) == 0
    assert res["noshear"]["hsc_z"] == 0
    assert not stamp.hsc_psf
    assert psf["n_epoch"] == 3


def test_z_raises_the_signal_to_noise():
    stamp, z = _stamp_and_z()
    s2n_r = _fit(stamp)[0]["noshear"]["s2n"]
    stamp, z = _stamp_and_z()
    stamp.hsc = {"z": z}
    s2n_rz = _fit(stamp)[0]["noshear"]["s2n"]
    assert s2n_rz > 1.1 * s2n_r


def test_catalogue_has_the_columns_of_the_bands_it_fits():
    z, g = (set(sp_ngmix.hsc_columns(b)) for b in "zg")
    for bands, has in (((), set()), (("z",), z), (("g",), g), (("z", "g"), z | g)):
        cols = sp_ngmix.empty_metacal_output(hsc_bands=bands)["noshear"]
        assert set(cols) & (z | g) == has
        assert ("s2n_r" in cols) == bool(bands)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_r_z_and_g_are_fitted_together(backend):
    """Three bands give three fluxes and PSFs. The same stamp as z or as g gives
    one fit under the other name, and more bands more S/N."""
    if backend == "jax":
        pytest.importorskip("jax")
    be = sp_ngmix.make_backend(backend, weight_source="exposure_weight")

    def fit(**hsc):
        stamp, _ = _stamp_and_z(seed=21)
        stamp.hsc = hsc
        prior, rng = sp_ngmix.object_prior(stamp)
        return be.fit([sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)])[0], stamp

    z, g = (_stamp_and_z(seed=s)[1] for s in (21, 22))
    g["gal"] = 0.5 * g["gal"]
    (three, stamp), (as_z, _), (as_g, _) = fit(z=z, g=g), fit(z=z), fit(g=z)
    assert stamp.hsc_failure is None and list(stamp.hsc_psf) == ["z", "g"]
    assert three.orig["n_epoch"] == as_z.orig["n_epoch"]
    for t in sp_ngmix.METACAL_TYPES:
        a, b, c = (r.resdict[t] for r in (three, as_z, as_g))
        assert [(x["hsc_z"], x["hsc_g"]) for x in (a, b, c)] == [(1, 1), (1, 0), (0, 1)]
        # two fits of the same pixels: equal but for a GPU's last digits
        assert np.allclose(
            (b["flux_z"], b["s2n_z"], b["s2n_r"]), (c["flux_g"], c["s2n_g"], c["s2n_r"]), rtol=1e-5)
        assert "flux_g" not in b and "flux_z" not in c
        assert np.isclose(a["flux_z"] / a["flux_g"], 2 * b["flux_z"] / a["flux_z"], rtol=0.15)
        assert a["s2n"] > b["s2n"] > b["s2n_r"]
        assert np.isclose(
            a["s2n"], np.sqrt(sum(a[f"s2n_{x}"] ** 2 for x in "rzg")), rtol=0.02)


def test_the_g_psf_is_stretched_to_the_colour():
    """T changes as the colour term says, the flux and the centre don't."""
    from tael import colour_term as ct

    offset, scale = np.array([0.3, -0.4]), 0.168
    psf = galsim.Convolve(
        galsim.Moffat(beta=3.0, fwhm=0.6).shear(g1=0.05), galsim.Pixel(scale)
    ).drawImage(nx=51, ny=51, scale=scale, method="no_pixel", offset=offset[::-1]).array.astype(float)

    def moments(im):
        m = galsim.hsm.FindAdaptiveMom(galsim.ImageD(im))
        T = 2 * (m.moments_sigma * scale) ** 2 / np.sqrt(1 - m.observed_shape.e**2)
        return T, m.observed_shape.g1, m.moments_centroid.x, m.moments_centroid.y

    before = moments(psf)
    for b_ln in (-0.06, ct.HSC_G_BLN_REF, 0.01):
        out = sp_ngmix.hsc_g_psf(psf, offset, scale, b_ln)
        after = moments(out)
        slope = ct.HSC_G_P_SEE + ct.HSC_G_DT_OPT_ARCSEC2 / before[0]
        dlnT = ct.HSC_G_OFFSET + slope * (b_ln - ct.HSC_G_BLN_REF)
        assert np.isclose(np.log(after[0] / before[0]), dlnT, atol=2e-5)
        assert np.allclose(after[1:], before[1:], atol=1e-4)
        assert np.isclose(out.sum(), psf.sum(), rtol=2e-3)

    for b_ln in (-0.004, ct.HSC_Z_BLN_REF, 0.002):
        out = sp_ngmix.hsc_psf(psf, offset, scale, b_ln, band="z")
        after = moments(out)
        slope = ct.HSC_Z_P_SEE + ct.HSC_Z_DT_OPT_ARCSEC2 / before[0]
        dlnT = ct.HSC_Z_OFFSET + slope * (b_ln - ct.HSC_Z_BLN_REF)
        assert np.isclose(np.log(after[0] / before[0]), dlnT, atol=2e-5)
        assert np.allclose(after[1:], before[1:], atol=1e-4)
        assert np.isclose(out.sum(), psf.sum(), rtol=2e-3)

    # Single-visit tael PSFs use the zero-offset single-visit law
    for b_ln in (-0.06, ct.HSC_G_BLN_REF, 0.01):
        out = sp_ngmix.hsc_g_psf(psf, offset, scale, b_ln, visit_psf=True)
        after = moments(out)
        slope = ct.HSC_G_VISIT_P_SEE + ct.HSC_G_VISIT_DT_OPT_ARCSEC2 / before[0]
        dlnT = slope * (b_ln - ct.HSC_G_BLN_REF)
        assert np.isclose(np.log(after[0] / before[0]), dlnT, atol=2e-5)
    for b_ln in (-0.004, ct.HSC_Z_BLN_REF, 0.002):
        out = sp_ngmix.hsc_psf(psf, offset, scale, b_ln, band="z", visit_psf=True)
        after = moments(out)
        slope = ct.HSC_Z_VISIT_P_SEE + ct.HSC_Z_VISIT_DT_OPT_ARCSEC2 / before[0]
        dlnT = slope * (b_ln - ct.HSC_Z_BLN_REF)
        assert np.isclose(np.log(after[0] / before[0]), dlnT, atol=2e-5)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_failed_joint_fit_is_the_r_only_fit(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _stamp_and_z()
    z["offset"] = None
    stamp.hsc = {"z": z}
    be = sp_ngmix.make_backend(backend, weight_source="exposure_weight")
    prior, rng = sp_ngmix.object_prior(stamp)
    job = sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)
    res, psf, orig = be.fit([job])[0]
    assert isinstance(stamp.hsc_failure, ValueError)
    assert not stamp.hsc and not stamp.hsc_psf

    r_stamp, _ = _stamp_and_z()
    prior, rng = sp_ngmix.object_prior(r_stamp)
    res_r, psf_r, orig_r = be.fit([sp_ngmix.ObjectJob(1, -1, r_stamp, prior, rng)])[0]
    for t in sp_ngmix.METACAL_TYPES:
        if backend == "numba":
            assert np.array_equal(res[t]["pars"], res_r[t]["pars"])
        else:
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
    stamp.hsc = {"z": z}
    be = sp_ngmix.make_backend(backend, weight_source="exposure_weight")
    prior, rng = sp_ngmix.object_prior(stamp)
    res, psf, orig = be.fit([sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)])[0]
    assert isinstance(stamp.hsc_failure, BootPSFFailure)
    assert not stamp.hsc and not stamp.hsc_psf

    r_stamp, _ = _stamp_and_z()
    prior, rng = sp_ngmix.object_prior(r_stamp)
    res_r, psf_r, orig_r = be.fit([sp_ngmix.ObjectJob(1, -1, r_stamp, prior, rng)])[0]
    for t in sp_ngmix.METACAL_TYPES:
        if backend == "numba":
            assert np.array_equal(res[t]["pars"], res_r[t]["pars"])
        else:
            np.testing.assert_allclose(res[t]["pars"], res_r[t]["pars"], rtol=1e-4, atol=1e-6)
    for a, b in ((psf, psf_r), (orig, orig_r)):
        for key in a:
            if backend == "numba":
                np.testing.assert_array_equal(a[key], b[key])
            else:
                np.testing.assert_allclose(a[key], b[key], rtol=1e-12, atol=1e-14)


class _Log:
    def __init__(self):
        self.lines = []

    def info(self, msg, *_):
        self.lines.append(msg)

    warning = error = info


def test_a_tile_whose_z_coadd_is_missing_is_fitted_in_r_and_says_why(tmp_path):
    """The tile step always writes hsc_z.pkl, so a lost one is an error."""
    from shapepipe.modules.tractor_package.tractor import prepare_hsc

    no_objects = dict.fromkeys(
        ("FLAGS", "SNR_WIN", "FLUX_RADIUS", "XWIN_WORLD", "YWIN_WORLD"), np.zeros(0))
    inst = object.__new__(sp_ngmix.Ngmix)
    inst._w_log = _Log()
    inst._hsc_paths = {"z": str(tmp_path / "prepared" / "hsc_z.pkl")}
    with pytest.raises(FileNotFoundError):
        inst._open_hsc()
    (tmp_path / "prepared").mkdir()
    prepare_hsc(no_objects, "123.456", "z", tmp_path, tmp_path / "prepared")
    assert inst._open_hsc() == {}
    assert "no Subaru z coadd" in inst._w_log.lines[0]


# --------------------------------------------------------------------------- #
# With per-image detection
# --------------------------------------------------------------------------- #

R_PSF = galsim.Moffat(beta=3.0, fwhm=0.75).shear(g1=0.05, g2=0.02)
Z_PSF = galsim.Moffat(beta=3.0, fwhm=0.6).shear(g1=-0.04, g2=0.03)


def _scene(objects, seed=5, z_phase=(0.3, -0.4)):
    """Two r epochs and a z stamp of ``(u, v, flux_r, flux_z, hlr, g1, g2)``."""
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
        stamp.ra.append(150.0)
        stamp.dec.append(2.0)
        stamp.gals.append(draw(R_PSF, wcs, 0))
        stamp.weights.append(np.ones((N, N)))
        stamp.flags.append(np.zeros((N, N), np.int32))
        stamp.psfs.append(R_PSF.drawImage(nx=N, ny=N, wcs=wcs).array)
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.zeros(2))
        stamp.psf_offsets.append(None)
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
    """Rows searched on the stamp's r epochs and fitted on all its bands."""
    be = sp_ngmix.make_backend(
        backend, per_image=True, weight_source="exposure_weight",
        defect_weighting=sp_ngmix.DEFECT_WEIGHTING,
    )
    hsc, stamp.hsc = stamp.hsc, {}
    rows = be.detect([stamp], [lambda uv: np.ones(len(uv), bool)])[0]
    stamp.hsc = hsc
    for row in rows:
        sp_ngmix.place(row, *row["sky"])
    prior, rng = sp_ngmix.object_prior(stamp)
    out = be.fit([sp_ngmix.ObjectJob(1, 0, stamp, prior, rng, rows)])[0]
    assert isinstance(out, sp_ngmix.PerImageResult), out
    return {
        t: [r[t] for r in out.rows if r[t].get("detected")]
        for t in sp_ngmix.METACAL_TYPES
    }


RED_PAIR = [
    (-1.0, 0.0, 2500.0, 7000.0, 0.3, 0.15, 0.0),
    (1.1, 0.2, 2000.0, 1500.0, 0.3, -0.1, 0.1),
]


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_z_joins_the_fit_of_every_row(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR)
    r_rows = _rows(stamp, backend)
    stamp, z = _scene(RED_PAIR)
    stamp.hsc = {"z": z}
    rz_rows = _rows(stamp, backend)
    assert stamp.hsc_failure is None and stamp.hsc_psf["z"]["orig"]["n_epoch"] == 1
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
    bright = [
        (u, v, 30 * fr, 30 * fz, h, g1, g2)
        for u, v, fr, fz, h, g1, g2 in RED_PAIR
    ]
    stamp, z = _scene(bright)
    r_rows = _rows(stamp)["noshear"]
    stamp, z = _scene(bright)
    stamp.hsc = {"z": z}
    rows = _rows(stamp)["noshear"]
    colour = {}
    for row, r_row in zip(rows, r_rows):
        truth = min(bright, key=lambda g: abs(g[0] - row["det_u"]))
        colour[truth[0]] = row["flux_z"] / row["flux"]
        assert colour[truth[0]] == pytest.approx(truth[3] / truth[2], rel=0.15)
        np.testing.assert_allclose(row["g"], r_row["g"], atol=0.05)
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
    stamp.hsc = {"z": z}
    for t, rows in _rows(stamp, backend).items():
        for a, b in zip(rows, r_rows[t]):
            hidden = a["det_u"] < 0
            assert a["hsc_z"] == int(not hidden), (t, a["det_u"])
            if hidden:
                if backend == "numba":
                    np.testing.assert_array_equal(a["pars"], b["pars"])
                else:
                    np.testing.assert_allclose(a["pars"], b["pars"], rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_a_rejected_visit_takes_z_from_the_rows_on_it(backend):
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR)
    r_rows = _rows(stamp, backend)
    stamp, z = _scene(RED_PAIR)
    epoch = sp_ngmix.ngmix.Jacobian(row=25.3, col=24.6, wcs=z["wcs"])
    row, col = np.round(epoch.get_rowcol(RED_PAIR[0][1], RED_PAIR[0][0])).astype(int)
    z["psf_wrong"][row, col] = True
    stamp.hsc = {"z": z}
    for t, rows in _rows(stamp, backend).items():
        for a, b in zip(rows, r_rows[t]):
            assert a["hsc_z"] == int(a["det_u"] > 0), (t, a["det_u"])
            if a["det_u"] < 0:
                if backend == "numba":
                    np.testing.assert_array_equal(a["pars"], b["pars"])
                else:
                    np.testing.assert_allclose(a["pars"], b["pars"], rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_row_takes_z_accounts_for_z_psf_offset(backend):
    """z_bmask and z_psf_wrong live on the input z stamp, offset by +psf_offset
    from the metacalibrated stamp origin used by row_on_stamp."""
    if backend == "jax":
        pytest.importorskip("jax")
    # Galaxy at (0, 0) with z_phase = (-0.45, -0.45):
    # raw input-stamp centre is at (24.55, 24.55), metacalibrated origin is (25, 25).
    # Pixel (26, 26) is 2.05 px (> 1.5 px) from the raw centre, so the z PSF is
    # valid there, whereas the unshifted metacal origin (25, 25) is only 1.41 px
    # away and would falsely reject z.
    centre_gal = [(0.0, 0.0, 4000.0, 6000.0, 0.4, 0.1, -0.05)]
    stamp, z = _scene(centre_gal, z_phase=(-0.45, -0.45))
    z["psf_wrong"][26, 26] = True
    stamp.hsc = {"z": z}
    for t, rows in _rows(stamp, backend).items():
        assert len(rows) == 1 and rows[0]["hsc_z"] == 1, t

    # Conversely, a defect at (23, 24) is 1.65 px from (24.55, 24.55), while at
    # (23, 25) for a galaxy at raw (24.15, 24.55) it is 1.24 px <= 1.5 px.
    from shapepipe.modules.ngmix_package import per_image_detection as pid

    z_epoch = pid.Epoch(np.eye(2) * 0.187, (25.0, 25.0))
    row = {"u": 0.0, "v": 0.0, "unshear": np.eye(2), "epochs": {"0-1"}}
    bmask = np.zeros((N, N), dtype=np.int32)
    psf_wrong = np.zeros((N, N), dtype=bool)
    psf_wrong[23, 25] = True  # 1.55 px from (24.55, 25), 2.0 px from (25, 25)
    # With z_psf_offset = (-0.6, 0.0), raw centre is (24.4, 25.0): dist 1.4 <= 1.5 -> False.
    def takes(offset):
        return pid.row_takes(
            row, ["0-1"], z_epoch, pid.HscEpoch("z", bmask, 0.25, psf_wrong, offset))

    assert not takes((-0.6, 0.0))
    # Same offset applied to visible(): MISSING pixel at (14, 25) is
    # 11.45 * 0.187 = 2.14" (> MISSING_LIGHT_REACH=2.1") from raw (25.45, 25.0),
    # vs 11.0 * 0.187 = 2.06" (< 2.1") from unshifted (25.0, 25.0).
    bmask[14, 25] = pid.MISSING
    psf_wrong[:] = False
    assert takes((0.45, 0.0))
    assert not takes((0.0, 0.0))


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.usefixtures("small_jax_batches")
def test_each_row_takes_each_band_or_not(backend):
    """A rejected visit of z under one galaxy takes z from its rows, not g."""
    if backend == "jax":
        pytest.importorskip("jax")
    stamp, z = _scene(RED_PAIR, seed=31)
    _, g = _scene(RED_PAIR, seed=32)
    at = sp_ngmix.ngmix.Jacobian(row=25.3, col=24.6, wcs=z["wcs"])
    row, col = np.round(at.get_rowcol(RED_PAIR[0][1], RED_PAIR[0][0])).astype(int)
    z["psf_wrong"][row, col] = True
    stamp.hsc = {"z": z, "g": g}
    left = np.sign(RED_PAIR[0][0])
    for t, rows in _rows(stamp, backend).items():
        assert len(rows) == 2
        for r in rows:
            assert r["hsc_g"] == 1 and r["s2n_g"] > 5
            assert r["hsc_z"] == int(np.sign(r["det_u"]) != left), t
            assert ("flux_z" in r) == bool(r["hsc_z"])


@pytest.mark.parametrize("band, name", [
    ("z", "WISHES.52.336.z.fits"), ("z", "WISHES.052.336.z.fits"),
    ("g", "calexp-CFIS_52_336.fits"), ("g", "calexp-CFIS_052_336.fits"),
])
def test_a_coadd_is_found_under_the_archives_name(tmp_path, monkeypatch, band, name):
    """The tile step finds both unpadded and zero-padded names of a coadd."""
    from shapepipe.modules.tractor_package.tractor import prepare_hsc
    from shapepipe.utilities import hsc

    def opened(path):
        raise hsc.TooFewMatches(f"opened {path}")

    (tmp_path / name).touch()
    monkeypatch.setattr(hsc, "HscCoadd", opened)
    none = {c: np.zeros(0) for c in ("FLAGS", "SNR_WIN", "FLUX_RADIUS", "XWIN_WORLD", "YWIN_WORLD")}
    pkl = prepare_hsc(none, "-052-336", band, tmp_path, tmp_path)
    assert pickle.loads(pkl.read_bytes()) == f"opened {tmp_path / name}"
