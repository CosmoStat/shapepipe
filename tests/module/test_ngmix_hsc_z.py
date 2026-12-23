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
    )
    return stamp, z


FIT = dict(
    metacal_psf="fitgauss", metacal_noise="fusion",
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
    assert stamp.z_psf is not None
    assert stamp.z_psf["orig"]["n_epoch"] == 1
    # The r PSF columns average the r epochs only.
    assert psf["n_epoch"] == 3


def test_without_z_the_fit_is_r_only():
    stamp, _ = _stamp_and_z()
    res, psf, _ = _fit(stamp)
    assert np.ndim(res["noshear"]["flux"]) == 0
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


def test_failed_joint_fit_is_the_r_only_fit():
    stamp, z = _stamp_and_z()
    z["offset"] = None  # the wcs centroid needs it: the z observation raises
    stamp.z = z
    backend = sp_ngmix.JointRZBackend(**FIT)
    prior, rng = sp_ngmix.object_prior(stamp)
    job = sp_ngmix.ObjectJob(1, -1, stamp, prior, rng)
    res, psf, orig = backend.fit([job])[0]
    assert isinstance(stamp.z_failure, ValueError)
    assert stamp.z is None and stamp.z_psf is None

    r_stamp, _ = _stamp_and_z()
    prior, rng = sp_ngmix.object_prior(r_stamp)
    res_r, psf_r, orig_r = sp_ngmix.do_ngmix_metacal(
        r_stamp, prior, rng, object_number=1, **FIT
    )
    for t in sp_ngmix.METACAL_TYPES:
        assert np.array_equal(res[t]["pars"], res_r[t]["pars"])
    for a, b in ((psf, psf_r), (orig, orig_r)):
        for key in a:
            np.testing.assert_array_equal(a[key], b[key])


@pytest.mark.parametrize(
    "backend, noise", [("jax", "fusion"), ("numba", "fusion"),
                       ("stock", "fixnoise")],
)
def test_hsc_z_needs_stock_and_fusion(backend, noise):
    with pytest.raises(ValueError, match="HSC z band needs"):
        sp_ngmix.Ngmix(
            ["x"] * 6, ".", "-1-1", 30.0, "x", None,
            metacal_noise=noise, backend=backend, hsc_z_path="z.fits",
        )


class _Log:
    def __init__(self):
        self.lines = []

    def info(self, msg, *_):
        self.lines.append(msg)

    warning = error = info


def test_process_writes_the_z_columns(tmp_path, monkeypatch):
    """Object 1 is fitted jointly; object 2's joint fit raises, so it is
    refitted on r and carries hsc_z 0 and NaN z columns."""
    from types import SimpleNamespace

    from astropy.io import fits

    stamps, zs = {}, {}
    for obj_id in (1, 2):
        stamps[obj_id], zs[obj_id] = _stamp_and_z(seed=obj_id)
    zs[2]["offset"] = None
    galaxies = {str(i): {"0-1": {"OFFSET": [0.0, 0.0]}} for i in stamps}

    class FakeZBand:
        offset = SimpleNamespace(dra_arcsec=0.0, ddec_arcsec=0.0, n_matched=0)

        def __init__(self, *args):
            pass

        def stamp(self, i_tile, stamp, obj_id):
            return zs[obj_id]

    tile = SimpleNamespace(obj_id=[1, 2], seg=None, rows=range(2))
    monkeypatch.setattr(sp_ngmix, "Tile_cat", lambda *args, **kwargs: tile)
    monkeypatch.setattr(sp_ngmix, "HscZBand", FakeZBand)
    monkeypatch.setattr(
        sp_ngmix, "prepare_postage_stamps",
        lambda vignet, obj_id, *args, **kwargs: stamps[obj_id],
    )
    monkeypatch.setattr(sp_ngmix.Ngmix, "log_mean_ellipticity", lambda s: None)
    monkeypatch.delenv("SP_SINGLE_EPOCH_DIR", raising=False)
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
    inst._backend = "stock"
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
    assert "HSC z band: 1 of 2 fitted objects jointly" in inst._w_log.lines
