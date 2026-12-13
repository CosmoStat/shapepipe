"""The HSC z band as a second band of the ngmix fit (HSC_Z_DIR)."""

import galsim
import numpy as np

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


def _fit(stamp):
    rng = np.random.RandomState(11)
    prior = sp_ngmix.get_prior(0.187, rng)
    return sp_ngmix.do_ngmix_metacal(
        stamp, prior, 1.0, rng, object_number=1,
        metacal_psf="fitgauss", metacal_noise="fusion",
        weight_source="exposure_weight", blend_handling="noisefill",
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
