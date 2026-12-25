"""Tests for the numba FusionFilter metacalibration engine."""

import galsim
import metacal
import metacal.metacalibration
import numpy as np
import pytest

from shapepipe.modules.ngmix_package import ngmix as sp
from shapepipe.modules.ngmix_package import numba_metacal as nm


def _synthetic_stamp(seed, snr=30.0, e=0.2, n_epochs=3):
    rng = np.random.RandomState(seed)
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.03, g2=-0.02)
    gal = galsim.Convolve(
        galsim.Exponential(half_light_radius=0.4).shear(g1=e, g2=0.0), psf
    )
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    clean = gal.drawImage(nx=dim, ny=dim, wcs=wcs).array
    sigma = np.sqrt((clean ** 2).sum()) / (snr / np.sqrt(n_epochs))
    stamp = sp.Postage_stamp(bkg_sub=False)
    for k in range(n_epochs):
        stamp.gals.append(clean + rng.normal(scale=sigma, size=(dim, dim)))
        stamp.weights.append(np.full((dim, dim), 1.0 / sigma ** 2))
        stamp.flags.append(np.zeros((dim, dim), dtype=np.int32))
        stamp.psfs.append(pim.copy())
        stamp.jacobs.append(wcs)
        stamp.offsets.append(np.zeros(2))
        stamp.bkg_rms.append(np.full((dim, dim), sigma))
        stamp.epoch_names.append(f"exp-{k}")
    return stamp


def test_metacal_images_match_metacal_on_a_diagonal_wcs(monkeypatch):
    """The operator matches esheldon/metacal when ``DECONV_FLOOR`` is 0."""
    monkeypatch.setattr(nm, "DECONV_FLOOR", 0.0)
    dim, scale = 51, 0.187
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale * 0.98)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.03, g2=-0.02)
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    rng = np.random.RandomState(3)
    gal = galsim.Convolve(galsim.Exponential(half_light_radius=0.5).shear(g1=0.2, g2=0.1), psf)
    img = gal.drawImage(nx=dim, ny=dim, wcs=wcs).array + rng.normal(scale=0.01, size=(dim, dim))
    noise_im = rng.normal(scale=0.01, size=(dim, dim))
    cen = (dim - 1) / 2
    obs = sp.ngmix.Observation(
        img, weight=np.full((dim, dim), 1e4),
        jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs),
        psf=sp.ngmix.Observation(pim, jacobian=sp.ngmix.Jacobian(row=cen, col=cen, wcs=wcs)),
        noise=noise_im,
    )
    sigma = 0.5
    jmat = np.array([[-scale, 0.0], [0.0, scale * 0.98]])
    ims, _, _ = nm.metacal_epoch(
        img, noise_im, pim, jmat, sigma_target=sigma * (1 + 2 * nm.SHEAR_STEP)
    )
    mc = metacal.metacal_obs(
        obs=obs, noise_filter=metacal.FusionFilter(), noise_kernel=metacal.DeltaImpulse(),
        target_psf=galsim.Gaussian(sigma=sigma, flux=float(pim.sum())), rng=rng,
        types=nm.METACAL_TYPES,
    )
    ref = {t: mc[t].image for t in nm.METACAL_TYPES}
    assert np.abs(ims[0] - ref["noshear"]).max() < 1e-5 * np.abs(ref["noshear"]).max()
    gal_only, _, _ = nm.metacal_epoch(
        img, np.zeros_like(noise_im), pim, jmat,
        sigma_target=sigma * (1 + 2 * nm.SHEAR_STEP),
    )
    mc0 = metacal.metacalibration.Metacal(
        img, pim, wcs, galsim.Gaussian(sigma=sigma), nm.METACAL_TYPES
    ).get_images()
    for i, t in enumerate(nm.METACAL_TYPES):
        assert np.abs(gal_only[i] - mc0[t]).max() < 1e-5 * np.abs(mc0[t]).max(), t
        e_numba = np.sum((ims[i] - gal_only[i]) ** 2)
        e_ref = np.sum((ref[t] - mc0[t]) ** 2)
        assert abs(e_numba / e_ref - 1.0) < 0.05, (t, e_numba, e_ref)


def test_every_fit_starts_from_its_own_image(monkeypatch):
    """Each metacal type's fit starts from that type's image alone."""
    calls, fit = [], nm.fit_gauss

    def record(start, images, *args):
        calls.append((np.array(start), images, args[:5]))
        return fit(start, images, *args)

    monkeypatch.setattr(nm, "fit_gauss", record)
    stamp = _synthetic_stamp(1000, snr=30.0)
    stamp.gals = [1e3 * g for g in stamp.gals]
    stamp.weights = [1e-6 * w for w in stamp.weights]
    stamp.bkg_rms = [1e3 * b for b in stamp.bkg_rms]
    rng = np.random.RandomState(1000)
    sp.do_ngmix_metacal(stamp, sp.get_prior(0.187, rng), rng)
    gal = [c for c in calls if len(c[1]) == len(stamp.gals)]
    assert len(gal) == len(nm.METACAL_TYPES)
    for start, images, data in gal:
        np.testing.assert_array_equal(start, nm._start(nm._template_flux(images, *data)))
    assert len({start[5] for start, _, _ in gal}) == len(nm.METACAL_TYPES)


def test_faint_elliptical_objects_converge():
    """Faint elliptical objects at S/N=12, |e|=0.6 converge on all five types."""
    for seed in range(2000, 2020):
        stamp = _synthetic_stamp(seed, snr=12.0, e=0.6)
        rng = np.random.RandomState(seed)
        res, _, _ = sp.do_ngmix_metacal(stamp, sp.get_prior(0.187, rng), rng)
        assert all(res[t]["flags"] == 0 for t in sp.METACAL_TYPES), seed


def _noise_of_the_five_images(psf, n=60):
    rng = np.random.default_rng(5)
    jac = np.eye(2) * 0.187
    images = [
        nm.metacal_epoch(rng.normal(size=psf.shape), rng.normal(size=psf.shape), psf, jac)[0]
        for _ in range(n)
    ]
    return np.var(images, axis=(0, 2, 3))


def test_the_five_images_are_equally_noisy_where_the_psf_transform_nearly_vanishes(
    monkeypatch,
):
    psf = galsim.Moffat(beta=3.0, fwhm=0.75).drawImage(nx=51, ny=51, scale=0.187).array
    psf = psf + 2.0e-4 * np.random.default_rng(11).normal(size=psf.shape)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) < 0.03 * var.mean(), var
    monkeypatch.setattr(nm, "DECONV_FLOOR", 0.0)
    var = _noise_of_the_five_images(psf)
    assert np.ptp(var) > 0.1 * var.mean(), var


@pytest.mark.parametrize("dim", [51, 48])
def test_fusion_added_noise_moves_with_the_galaxy(dim):
    """FusionFilter's added white noise is sheared with the galaxy on patches and stamps."""
    scale = 0.187
    cen = (dim - 1) / 2.0
    dx, dy = 8.0, 6.0
    jmat = np.array([[-scale, 0.0], [0.0, scale]])
    wcs = galsim.JacobianWCS(-scale, 0.0, 0.0, scale)
    psf = galsim.Moffat(beta=2.5, fwhm=0.7).shear(g1=0.05, g2=-0.04)
    pim = psf.drawImage(nx=dim, ny=dim, wcs=wcs).array
    yy, xx = np.mgrid[:dim, :dim]
    blob = np.exp(-0.5 * ((yy - (cen + dy)) ** 2 + (xx - (cen + dx)) ** 2) / 1.5 ** 2)
    ims, _, _ = nm.metacal_epoch(np.zeros((dim, dim)), blob, pim, jmat)

    def centroid(im):
        w = im * im
        s = w.sum()
        return float((w * xx).sum() / s), float((w * yy).sum() / s)

    x1p, y1p = centroid(ims[1])
    x1m, y1m = centroid(ims[2])
    assert abs((x1p - x1m) - 2.0 * nm.SHEAR_STEP * dx) < 0.03, (x1p - x1m)
    assert abs((y1p - y1m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (y1p - y1m)

    x2p, y2p = centroid(ims[3])
    x2m, y2m = centroid(ims[4])
    assert abs((x2p - x2m) + 2.0 * nm.SHEAR_STEP * dy) < 0.03, (x2p - x2m)
    assert abs((y2p - y2m) + 2.0 * nm.SHEAR_STEP * dx) < 0.03, (y2p - y2m)

    import jax
    jax.config.update("jax_enable_x64", True)
    from shapepipe.modules.ngmix_package.jax_metacal import make_batched_metacal_fn

    mcal_jax = make_batched_metacal_fn(stamp_size=dim, fp32=False)
    z = np.zeros((1, 1, dim, dim))
    jims, *_ = mcal_jax(z, blob[None, None], pim[None, None], np.ones_like(z), jmat[None, None])
    np.testing.assert_allclose(np.asarray(jims[0, :, 0]), ims, rtol=1e-6, atol=1e-8)


def test_a_singular_fit_fails_its_own_row(monkeypatch):
    v, u = np.mgrid[-5:6, -5:6] * 0.187
    images, weights = np.zeros((1, 11, 11)), np.ones((1, 11, 11))
    start = np.array([0.0, 0.0, 0.0, 0.0, 0.25, 1.0])
    monkeypatch.setattr(
        nm, "_lm",
        lambda *_: (start, True, 9, 100.0, np.full((6, 6), 1e20), np.ones(1), np.ones(1)),
    )
    res = nm.fit_gauss(
        start, images, weights, v[None], u[None], np.array([0.035]),
        np.array([0.3]), sp.get_prior(0.187, np.random.RandomState(1)),
    )
    assert res == {"flags": nm.FIT_FAILED, "nfev": 9}


@pytest.mark.parametrize("rotated", [False, True])
def test_fusion_filter_handles_nyquist_row_for_narrow_psf(rotated):
    """A narrow PSF reaches Nyquist rings; full-grid reflection matches _solve_fusion_filters_nb."""
    dim = 51
    scale = 0.187
    if rotated:
        c, s = np.cos(0.4), np.sin(0.4)
        jmat = scale * np.array([[c, -s], [s, c]]) @ np.array([[1.03, 0.02], [0.01, 0.97]])
    else:
        jmat = np.array([[scale, 0.0], [0.0, scale]])
    cen = (dim - 1) / 2.0
    yy, xx = np.mgrid[:dim, :dim].astype(np.float64) - cen
    psf = np.exp(-0.5 * (xx * xx / 1.03 + yy * yy / 0.97 - 2 * (-0.02) * xx * yy) / 0.95 ** 2)
    psf /= psf.sum()
    npad, npix = nm.default_pad_and_npix(dim)
    k1_y, k1_x, ramp, _ = nm._cpu_static_grids(dim, npad, npix)
    r = dim // 2
    frac = (dim - 1.0) / 2.0 - r
    sig, _ = nm.psf_sigma(psf, jmat)
    sig *= 1.0 + 2.0 * nm.SHEAR_STEP
    pf = float(psf.sum())
    h_psf = nm._rfft2_shifted(psf, npad, dim, r, np.float64, None)
    t_psf = nm._mirror_rfft_pad_nb(h_psf, npad).view(np.float64)
    mk_p = nm._maxk_scan_half_nb(h_psf, pf, npad, nm.LANCZOS15_KRANGE_PIX)
    dk_pad = 2.0 * np.pi / npad
    max_ix_d = min(int(np.ceil(nm.LANCZOS15_KRANGE_PIX / dk_pad)), npad // 2)
    _, _, _, pts_h, pts_rot_h = nm._build_nb(
        t_psf, t_psf, t_psf, npad, npix, k1_y, k1_x, ramp,
        np.ascontiguousarray(np.linalg.inv(jmat).T), np.ascontiguousarray(jmat.T),
        nm._SHEAR_MATS, pf, sig, mk_p ** 2, mk_p ** 2, mk_p ** 2,
        min((max_ix_d + 1) * dk_pad, mk_p) ** 2, frac,
        2.0 * np.log(1e5) / sig ** 2, (nm.DECONV_FLOOR * pf) ** 2, np.float64, np.complex128,
    )
    hfilt, nvf = nm._solve_fusion_filters_nb(pts_h, pts_rot_h, jmat, npix)
    # Compare against an explicit full-grid ring solve (no half-plane mirroring).
    half = npix // 2
    nhalf = half + 1
    k1 = 2.0 * np.pi / npix * np.where(np.arange(npix) < half, np.arange(npix), np.arange(npix) - npix)
    j_inv_t = np.linalg.inv(jmat).T
    inv_dk = npix * np.sqrt(abs(np.linalg.det(jmat))) / (2.0 * np.pi)
    ky_g, kx_g = np.meshgrid(k1, k1, indexing="ij")
    ksx = j_inv_t[0, 0] * kx_g + j_inv_t[0, 1] * ky_g
    ksy = j_inv_t[1, 0] * kx_g + j_inv_t[1, 1] * ky_g
    km = np.hypot(ksx, ksy)
    ring = np.rint(km * inv_dk).astype(np.int64)
    nb = int(ring.max()) + 1
    iy_g, ix_g = np.meshgrid(np.arange(npix), np.arange(npix), indexing="ij")
    ry = np.where(ix_g < nhalf, iy_g, np.where(iy_g == 0, 0, npix - iy_g))
    rx = np.where(ix_g < nhalf, ix_g, npix - ix_g)
    pts_full = pts_h[:, ry, rx]
    ang = np.arctan2(ksy, ksx) % (2.0 * np.pi)
    k2 = ksx * ksx + ksy * ksy
    with np.errstate(divide="ignore", invalid="ignore"):
        cc2 = np.where(k2 > 0, (ksx * ksx - ksy * ksy) / k2, 1.0)
        ss2 = np.where(k2 > 0, 2.0 * ksx * ksy / k2, 0.0)
    cc6 = cc2 * (4.0 * cc2 * cc2 - 3.0)
    ss6 = ss2 * (3.0 - 4.0 * ss2 * ss2)
    means = np.zeros((5, nb))
    c2 = np.zeros((5, nb))
    s2 = np.zeros((5, nb))
    c6 = np.zeros((5, nb))
    s6 = np.zeros((5, nb))
    for b in range(nb):
        m = ring == b
        if not np.any(m):
            continue
        th = ang[m]
        order = np.argsort(th)
        th = th[order]
        before = np.roll(th, 1)
        before[0] -= 2.0 * np.pi
        after = np.roll(th, -1)
        after[-1] += 2.0 * np.pi
        w = 0.5 * (after - before) / (2.0 * np.pi)
        pf_b = pts_full[:, m][:, order]
        means[:, b] = pf_b @ w
        c2[:, b] = pf_b @ (w * cc2[m][order])
        s2[:, b] = pf_b @ (w * ss2[m][order])
        c6[:, b] = pf_b @ (w * cc6[m][order])
        s6[:, b] = pf_b @ (w * ss6[m][order])
    cmean = means.max(axis=0)
    camp2 = (2.0 * np.hypot(c2, s2)).max(axis=0)
    camp6 = (2.0 * np.hypot(c6, s6)).max(axis=0)
    km_h = km[:, :nhalf]
    kf = km_h * inv_dk
    b0 = np.minimum(kf.astype(np.int64), nb - 2)
    fb = np.where(kf >= nb - 1, 1.0, kf - b0)
    b1 = b0 + 1
    cm_i = (1.0 - fb) * cmean[b0] + fb * cmean[b1]
    a2_i = (1.0 - fb) * camp2[b0] + fb * camp2[b1]
    a6_i = (1.0 - fb) * camp6[b0] + fb * camp6[b1]
    eps_t = 1e-4 * pts_rot_h.max(axis=(1, 2))
    h_ref = np.zeros_like(hfilt)
    for t in range(5):
        pt = pts_rot_h[t]
        pos = pt > 0
        taper = np.where(pos, pt / (pt + eps_t[t]), 0.0)
        dm = cm_i - ((1.0 - fb) * means[t, b0] + fb * means[t, b1])
        c2k = (1.0 - fb) * c2[t, b0] + fb * c2[t, b1]
        s2k = (1.0 - fb) * s2[t, b0] + fb * s2[t, b1]
        c6k = (1.0 - fb) * c6[t, b0] + fb * c6[t, b1]
        s6k = (1.0 - fb) * s6[t, b0] + fb * s6[t, b1]
        padd = dm + (a2_i - 2.0 * (c2k * cc2[:, :nhalf] + s2k * ss2[:, :nhalf])) + (
            a6_i - 2.0 * (c6k * cc6[:, :nhalf] + s6k * ss6[:, :nhalf])
        )
        padd = np.maximum(padd, 0.0)
        hraw = np.where(pos & (padd > 0), np.minimum(np.sqrt(padd / np.where(pos, pt, 1.0)), 1.0), 0.0)
        h_ref[t] = hraw * taper
    # Rings where anisotropic WCS maps two collinear lattice points to identical
    # theta can break sort ties differently; check whole-plane to 1e-4 (the
    # unfixed Nyquist bug is ~0.02-0.37) and every Nyquist ring to 1e-12.
    np.testing.assert_allclose(hfilt, h_ref, rtol=0.0, atol=1e-4)
    nyq_rings = set(ring[half, :].tolist()) | set(ring[:, half].tolist())
    nyq_mask = np.isin(ring[:, :nhalf], list(nyq_rings))
    np.testing.assert_allclose(hfilt[:, nyq_mask], h_ref[:, nyq_mask], rtol=0.0, atol=1e-12)
    assert np.isfinite(nvf) and nvf > 1.0
