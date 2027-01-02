"""Tests for ``shapepipe.modules.tractor_package`` and ``tile_photometry_runner``."""

from __future__ import annotations

import configparser
import logging
import pickle
from pathlib import Path

import jax.numpy as jnp
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter

from shapepipe.modules.tractor_package import (
    BAND_ZP,
    BANDS,
    EXT_COEFF,
    OBJECT_ID_OFFSET,
    PIX_SCALE,
    calibration,
    fit_tile_arrays,
    hankel,
    jax_backend,
    scenes,
    tile,
)
from shapepipe.modules.tractor_package.constants import (
    FLAG_NOT_FITTED,
    MAX_FRACMASKED,
    NPAR,
    PRIOR_SIG,
)
from shapepipe.modules.tile_photometry_runner import tile_photometry_runner
from shapepipe.modules.tractor_package.tractor import TractorPhotometry


def _gaussian_psf(
    size: int = 21,
    sigma: float = 2.0,
    e1: float = 0.0,
    e2: float = 0.0,
) -> np.ndarray:
    """Build a normalised elliptical Gaussian PSF stamp."""
    yy, xx = np.mgrid[:size, :size] - (size - 1) / 2.0
    inv = 1.0 / (1.0 - e1 * e1 - e2 * e2)
    mxx = ((1.0 - e1) ** 2 + e2 * e2) * inv
    myy = ((1.0 + e1) ** 2 + e2 * e2) * inv
    mxy = -2.0 * e2 * inv
    r2 = (mxx * xx * xx + 2.0 * mxy * xx * yy + myy * yy * yy) / (
        sigma * sigma
    )
    psf = np.exp(-0.5 * r2).astype(np.float32)
    return psf / psf.sum()


def _templates(thetas, x0, y0, psf_k, kx, ky, tbl, stamp_s, fft_n):
    """Unit-flux images of the sources and their derivatives, as arrays."""
    return tuple(
        np.stack([
            draw(np.asarray(theta, np.float32), np.float32(a), np.float32(b),
                 False, psf_k, kx, ky, tbl, stamp_s, fft_n)
            for theta, a, b in zip(thetas, x0, y0)
        ])
        for draw in (jax_backend._template_one, jax_backend._gradient_one)
    )


def _render_scene(thetas, fluxes, x0, y0, psf_k, stamp_s):
    """Render a noise-free multi-band scene using the Hankel Sersic engine."""
    fft_n = jax_backend.fft_size(stamp_s)
    kx, ky = jax_backend.kgrid(fft_n)
    tbl = jnp.asarray(hankel.hankel_table()["spline"], jnp.float32)
    t_img, _ = _templates(thetas, x0, y0, psf_k, kx, ky, tbl, stamp_s, fft_n)
    return np.einsum(
        "kb,kbyx->byx",
        np.asarray(fluxes, dtype=np.float32),
        t_img,
    )


def test_the_sersic_table_needs_no_file(tmp_path, monkeypatch):
    """The table is computed, reading and writing nothing on disk, and its
    untruncated n = 0.5 row is a Gaussian's transform."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("SP_JAX_CACHE_DIR", str(tmp_path))
    hankel.hankel_table.cache_clear()
    table = hankel.hankel_table()
    assert not list(tmp_path.iterdir())
    np.testing.assert_allclose(table["s_hat"][:, 0], 1.0, atol=1e-6)
    assert hankel.hankel_table() is table

    untrunc = hankel.hankel_table(trunc=None)
    row = int(np.argmin(np.abs(untrunc["n_grid"] - 0.5)))
    q = 10.0 ** untrunc["logq_grid"]
    gauss = np.exp(-(q**2) / (4.0 * np.log(2.0)))
    np.testing.assert_allclose(untrunc["s_hat"][row], gauss, atol=1e-10)
    np.testing.assert_allclose(table["s_hat"][row], gauss, atol=1e-6)
    np.testing.assert_allclose(untrunc["s_hat"][:, 0], 1.0, atol=1e-6)


def test_analytic_kspace_derivatives_match_jax_jacfwd():
    """Analytic k-space template Jacobian must match jax.jacfwd to 1e-4."""
    import jax


    rng = np.random.default_rng(42)
    stamp_s = 32
    fft_n = jax_backend.fft_size(stamp_s)
    kx, ky = jax_backend.kgrid(fft_n)
    tbl = jnp.asarray(
        hankel.hankel_table()["spline"], dtype=jnp.float32
    )
    psfs = np.stack(
        [_gaussian_psf(21, s, 0.05, -0.03) for s in (1.7, 2.2, 3.0)]
    )
    psf_k = jax_backend.precompute_psf_k(psfs, fft_n)

    for trial in range(8):
        point = trial == 0
        theta = jnp.array(
            [
                rng.uniform(-1.5, 1.5),
                rng.uniform(-1.5, 1.5),
                np.log(rng.uniform(0.5, 6.0)),
                rng.uniform(0.7, 4.5),
                rng.uniform(-0.4, 0.4),
                rng.uniform(-0.4, 0.4),
            ],
            dtype=jnp.float32,
        )
        x0 = jnp.float32(rng.uniform(8.0, 24.0))
        y0 = jnp.float32(rng.uniform(8.0, 24.0))
        dt_an = jax_backend._gradient_one(
            theta, x0, y0, jnp.bool_(point), psf_k, kx, ky, tbl, stamp_s, fft_n
        )
        fn = lambda th: jax_backend._template_one(  # noqa: E731
            th, x0, y0, jnp.bool_(point), psf_k, kx, ky, tbl, stamp_s, fft_n
        )
        dt_ref = jnp.moveaxis(jax.jacfwd(fn)(theta), -1, 0)

        np.testing.assert_allclose(
            np.asarray(dt_an), np.asarray(dt_ref), atol=2e-5, rtol=1e-4
        )


def test_schur_shape_covariance_matches_full_block_inverse():
    """FLUXERR_TOT variance must match the exact (6K + BK) block inverse."""
    rng = np.random.default_rng(7)
    stamp_s, n_bands, n_src = 32, 4, 2
    fft_n = jax_backend.fft_size(stamp_s)
    kx, ky = jax_backend.kgrid(fft_n)
    tbl = jnp.asarray(hankel.hankel_table()["spline"], jnp.float32)

    psfs = np.stack([_gaussian_psf(21, s) for s in (1.6, 1.9, 2.2, 2.8)])
    psf_k = jax_backend.precompute_psf_k(psfs, fft_n)
    theta = np.array(
        [
            [0.1, -0.2, np.log(2.5), 1.4, 0.15, -0.1],
            [-0.1, 0.1, np.log(1.8), 2.2, -0.1, 0.2],
        ],
        dtype=np.float32,
    )
    x0 = np.array([15.3, 20.8], dtype=np.float32)
    y0 = np.array([16.1, 14.5], dtype=np.float32)
    flux_true = np.array(
        [[500.0, 800.0, 1200.0, 1500.0], [300.0, 900.0, 600.0, 400.0]],
        dtype=np.float32,
    )
    img = _render_scene(theta, flux_true, x0, y0, psf_k, stamp_s)
    sigma = np.array([1.2, 1.0, 0.9, 1.5], dtype=np.float32)
    noisy = img + (
        sigma[:, None, None] * rng.standard_normal(img.shape)
    ).astype(np.float32)
    ivar = np.broadcast_to((1.0 / sigma**2)[:, None, None], img.shape).astype(
        np.float32
    )

    active = np.ones(n_src, dtype=bool)
    point = np.zeros(n_src, dtype=bool)
    # No step: the fluxes and errors at these shapes, the priors' centres.
    out = {
        k: v[0] for k, v in jax_backend.fit_scenes(
            noisy[None], ivar[None], psfs[None], x0[None], y0[None],
            theta[None], point[None], active[None], n_iter=0,
        ).items()
    }

    # Brute-force full normal matrix M of size (6K + B*K) x (6K + B*K).
    t_img, dt_img = _templates(
        theta, x0, y0, psf_k, kx, ky, tbl, stamp_s, fft_n
    )
    t_flat = t_img.reshape(n_src, n_bands, -1).astype(np.float64)
    w_flat = ivar.reshape(n_bands, -1).astype(np.float64)
    d_flat = noisy.reshape(n_bands, -1).astype(np.float64)
    f_hat, gram, _, _ = jax_backend._solve_fluxes(
        t_flat.astype(np.float32),
        active,
        d_flat.astype(np.float32),
        w_flat.astype(np.float32),
    )
    dim_th = n_src * NPAR
    dim_f = n_bands * n_src
    m_full = np.zeros((dim_th + dim_f, dim_th + dim_f), dtype=np.float64)
    jac_c = (
        dt_img.reshape(n_src, NPAR, n_bands, -1).astype(np.float64)
        * f_hat.T[:, None, :, None].astype(np.float64)
    ).reshape(dim_th, n_bands, -1)
    jac_cw = jac_c * w_flat[None]
    psig = np.asarray(PRIOR_SIG, dtype=np.float64)
    pw = np.tile(1.0 / (psig * psig), n_src)
    m_full[:dim_th, :dim_th] = np.einsum("ibp,jbp->ij", jac_cw, jac_c)
    m_full[:dim_th, :dim_th] += np.diag(pw)
    for b in range(n_bands):
        sl = slice(dim_th + b * n_src, dim_th + (b + 1) * n_src)
        m_full[sl, sl] = gram[b].astype(np.float64)
        ab = np.einsum("ip,kp->ik", jac_cw[:, b, :], t_flat[:, b, :])
        m_full[:dim_th, sl] = ab
        m_full[sl, :dim_th] = ab.T

    cov_full = np.linalg.inv(m_full)
    expected_var_tot = np.array(
        [
            cov_full[dim_th + b * n_src, dim_th + b * n_src]
            for b in range(n_bands)
        ]
    )
    np.testing.assert_allclose(
        out["flux_var_tot"], expected_var_tot, rtol=1e-4
    )
    var_fixed = 1.0 / out["flux_ivar"]
    var_iso = 1.0 / out["flux_ivar_iso"]
    assert np.all(out["flux_var_tot"] >= var_fixed - 1e-6)
    assert np.all(var_fixed >= var_iso - 1e-6)


def test_90deg_rotation_invariance():
    """Rotating images, PSFs, and positions by 90 deg preserves fluxes."""
    rng = np.random.default_rng(2026)
    stamp_s = 32
    fft_n = jax_backend.fft_size(stamp_s)
    psfs = np.stack(
        [_gaussian_psf(21, s, 0.06, -0.04) for s in (1.8, 2.2, 2.6)]
    )
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)

    x0 = np.array([[15.3, 21.7]], dtype=np.float32)
    y0 = np.array([[16.4, 13.8]], dtype=np.float32)
    th_true = np.array(
        [
            [0.25, -0.35, np.log(2.4), 1.7, 0.22, -0.14],
            [-0.1, 0.15, np.log(1.6), 1.1, -0.15, 0.18],
        ],
        dtype=np.float32,
    )
    fl_true = np.array(
        [[600.0, 950.0, 1200.0], [450.0, 220.0, 150.0]], dtype=np.float32
    )
    img = _render_scene(th_true, fl_true, x0[0], y0[0], psf_k[0], stamp_s)
    noise = rng.normal(0.0, 0.8, size=img.shape).astype(np.float32)
    data = (img + noise)[None]
    ivar = np.full_like(data, 1.0 / (0.8**2))
    th0 = np.zeros((1, 2, NPAR), dtype=np.float32)
    th0[..., 2] = np.log(2.0)
    th0[..., 3] = 1.2
    active = np.ones((1, 2), dtype=bool)
    point = np.zeros_like(active)

    out0 = jax_backend.fit_scenes(
        data, ivar, psfs[None], x0, y0, th0, point, active, n_iter=12
    )

    data_rot = np.rot90(data, k=1, axes=(2, 3)).copy()
    ivar_rot = np.rot90(ivar, k=1, axes=(2, 3)).copy()
    psfs_rot = np.rot90(psfs, k=1, axes=(1, 2)).copy()
    x0_rot = y0.copy()
    y0_rot = (stamp_s - 1.0 - x0).copy()

    out90 = jax_backend.fit_scenes(
        data_rot,
        ivar_rot,
        psfs_rot[None],
        x0_rot,
        y0_rot,
        th0,
        point,
        active,
        n_iter=12,
    )

    np.testing.assert_allclose(out0["flux"], out90["flux"], rtol=2e-3)
    np.testing.assert_allclose(
        out0["flux_ivar"], out90["flux_ivar"], rtol=3e-3
    )
    np.testing.assert_allclose(
        out0["flux_var_tot"], out90["flux_var_tot"], rtol=5e-3
    )
    np.testing.assert_allclose(out0["skysig"], out90["skysig"], atol=1e-2)
    np.testing.assert_allclose(out0["rchisq"], out90["rchisq"], rtol=3e-3)
    np.testing.assert_allclose(
        out0["theta"][0, 0, 4:6], -out90["theta"][0, 0, 4:6], atol=5e-3
    )


def test_blended_unlike_colour_deblending_beats_gaap():
    """Tractor removes >0.15 mag GAaP colour pull on a close unlike blend."""
    rng = np.random.default_rng(99)
    stamp_s = 32
    fft_n = jax_backend.fft_size(stamp_s)
    sigmas = [s / 2.3548 / PIX_SCALE for s in (0.85, 0.75, 0.69, 1.15, 0.72)]
    psfs = np.stack([_gaussian_psf(25, s) for s in sigmas])
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)

    x0 = np.array([[16.0, 22.5]], dtype=np.float32)
    y0 = np.array([[16.0, 16.0]], dtype=np.float32)
    th_true = np.array(
        [
            [0.0, 0.0, np.log(2.5), 2.0, 0.1, -0.05],
            [0.0, 0.0, np.log(3.0), 1.0, -0.1, 0.1],
        ],
        dtype=np.float32,
    )
    f_tgt = np.array([120.0, 302.0, 1000.0, 1585.0, 2000.0], dtype=np.float32)
    f_nbr = np.array(
        [1500.0, 2080.0, 2500.0, 2600.0, 2650.0], dtype=np.float32
    )
    img = _render_scene(
        th_true, np.vstack([f_tgt, f_nbr]), x0[0], y0[0], psf_k[0], stamp_s
    )
    noise = rng.normal(0.0, 0.25, size=img.shape).astype(np.float32)
    data = (img + noise)[None]
    ivar = np.full_like(data, 1.0 / (0.25**2))
    th0 = np.zeros((1, 2, NPAR), dtype=np.float32)
    th0[..., 2] = np.log(2.2)
    th0[..., 3] = 1.2
    active = np.ones((1, 2), dtype=bool)

    res = jax_backend.fit_scenes(
        data,
        ivar,
        psfs[None],
        x0,
        y0,
        th0,
        np.zeros_like(active),
        active,
        n_iter=12,
    )
    sig_w = np.array([4.5], dtype=np.float32)
    gf, _ = jax_backend.gaap_photometry(
        data, ivar, psf_k, np.zeros(1, np.int32), x0[:, 0], y0[:, 0], sig_w
    )

    true_gr = -2.5 * np.log10(f_tgt[1] / f_tgt[2])
    tr_gr = -2.5 * np.log10(res["flux"][0, 1] / res["flux"][0, 2])
    gaap_gr = -2.5 * np.log10(gf[0, 1] / gf[0, 2])

    assert abs(tr_gr - true_gr) < 0.03
    assert abs(gaap_gr - true_gr) > 0.15


def test_skysig_flags_flat_artefact_and_refit_recovers_flux():
    """Flat stray light triggers SKYSIG > 7 and sky refit recovers flux."""
    rng = np.random.default_rng(77)
    height, width, n_bands = 128, 128, 3
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.0, 2.6)])
    fft_n = jax_backend.fft_size(32)
    psf_k = jax_backend.precompute_psf_k(psfs, fft_n)

    img = rng.normal(0.0, 1.0, size=(n_bands, height, width)).astype(
        np.float32
    )
    ivar = np.ones_like(img)
    x = np.array([40.2, 88.6], dtype=np.float64)
    y = np.array([64.1, 64.3], dtype=np.float64)
    fl_true = np.array([400.0, 600.0, 500.0], dtype=np.float32)
    th = np.array(
        [[0.0, 0.0, np.log(2.0), 1.2, 0.05, -0.05]], dtype=np.float32
    )
    stamp = _render_scene(th, fl_true[None], [16.0], [16.0], psf_k, 32)
    for xi, yi in zip(x, y):
        ix, iy = int(round(xi)) - 16, int(round(yi)) - 16
        img[:, iy : iy + 32, ix : ix + 32] += stamp

    img[2, 40:88, 16:64] += 5.0

    cells = np.tile(np.arange(len(psfs)), (2, 1))
    rmag = np.array([21.5, 21.5], dtype=np.float64)
    fr = np.array([2.5, 2.5], dtype=np.float64)
    raw_flag, _ = fit_tile_arrays(
        img,
        ivar,
        psfs,
        cells,
        x,
        y,
        rmag,
        fr,
        fr_star=1.8,
        noise_corr=np.ones(n_bands, dtype=np.float32),
        backend="cpu",
        sky=False,
        sky_refit_sigma=None,
    )
    assert raw_flag["skysig"][0, 2] > 7.0
    assert abs(raw_flag["skysig"][1, 2]) < 3.5

    raw_refit, _ = fit_tile_arrays(
        img,
        ivar,
        psfs,
        cells,
        x,
        y,
        rmag,
        fr,
        fr_star=1.8,
        noise_corr=np.ones(n_bands, dtype=np.float32),
        backend="cpu",
        sky=False,
        sky_refit_sigma=5.0,
    )
    assert abs(raw_refit["flux"][0, 2] / fl_true[2] - 1.0) < 0.05
    np.testing.assert_allclose(
        raw_refit["flux"][1], raw_flag["flux"][1], rtol=1e-6
    )


@pytest.mark.parametrize("angle", [0.0, 0.4, np.pi / 4])
def test_an_ellipticity_at_its_bound_is_held_at_any_angle(angle):
    """A streak thinner than any shape allowed converges, as well at 45 degrees as
    along an axis, with the size and flux of the best allowed shape."""
    fits_ = []
    for a in (0.0, angle):
        yy, xx = np.mgrid[:48, :48] - 23.5
        along = xx * np.cos(a / 2) + yy * np.sin(a / 2)
        across = yy * np.cos(a / 2) - xx * np.sin(a / 2)
        streak = np.exp(-0.5 * ((along / 9.0) ** 2 + (across / 1.8) ** 2))
        psf = _gaussian_psf(21, 1.75)[None, None].astype(np.float32)
        theta0 = np.array([[[0, 0, np.log(4.0), 1.0, 0, 0]]], np.float32)
        fits_.append(jax_backend.fit_scenes(
            (30.0 * streak)[None, None].astype(np.float32),
            np.ones((1, 1, 48, 48), np.float32),
            psf, np.full((1, 1), 23.5, np.float32),
            np.full((1, 1), 23.5, np.float32), theta0,
            np.zeros((1, 1), bool), np.ones((1, 1), bool),
        ))
    axis, turned = fits_
    shape = turned["theta"][0, 0]
    assert np.hypot(shape[4], shape[5]) == pytest.approx(0.9, abs=1e-3)
    assert turned["converged"].all() and turned["n_steps"][0] < 40
    np.testing.assert_allclose(shape[2:4], axis["theta"][0, 0, 2:4], atol=0.03)
    np.testing.assert_allclose(turned["flux"], axis["flux"], rtol=0.01)


def test_the_light_of_faint_galaxies_is_not_taken_for_sky():
    """Beside catalogued objects the sky is right to 1% of the noise."""
    rng = np.random.default_rng(12)
    side, n_obj, sky = 600, 250, 7.0
    img = rng.normal(sky, 1.0, (side, side)).astype(np.float32)
    x, y = rng.uniform(25.0, side - 25.0, (2, n_obj))
    yy, xx = np.mgrid[-20:21, -20:21]
    galaxy = np.exp(-np.hypot(xx, yy) / 4.0)
    for i, j in zip(np.rint(x).astype(int), np.rint(y).astype(int)):
        img[j - 20 : j + 21, i - 20 : i + 21] += galaxy
    clear = tile.clear_of_objects(
        img.shape, x, y, np.full(n_obj, 23.5), np.full(n_obj, 5.0)
    )
    # Every object is left out whole, and most of the sky is kept.
    assert not clear[np.rint(y).astype(int), np.rint(x).astype(int)].any()
    assert clear.mean() > 0.2
    good, ivar = np.ones(img.shape, bool), np.ones_like(img)
    left = {}
    for name, where in (("all", None), ("clear", clear)):
        out, _, info = tile.calibrate_band(img, ivar, good, clear=where)
        left[name] = out[clear].mean()
        assert info["sky_sigma"] == pytest.approx(1.0, abs=0.03)
    assert abs(left["clear"]) < 0.01
    assert left["all"] < -0.03


@pytest.mark.parametrize("light_in_variance", (False, True))
def test_the_colours_sky_follows_the_coadd_between_mesh_cells(light_in_variance):
    """A sky that waves within a mesh cell leaves no light in empty apertures, also
    where the variance holds the pixels' own light, as Subaru's does; pixels without
    data stay as they are, and a galaxy keeps its flux."""
    rng = np.random.default_rng(8)
    side = 1200
    yy, xx = np.mgrid[:side, :side]
    wave = 0.3 * np.sin(2 * np.pi * xx / 600) * np.sin(2 * np.pi * yy / 600)
    img = (wave + rng.normal(0.0, 1.0, (side, side))).astype(np.float32)
    ivar = 1.0 / (1.0 + 0.1 * img * light_in_variance)
    galaxy = 2.0 * np.exp(-np.hypot(xx - 600, yy - 500) / 6.0)
    img += galaxy.astype(np.float32)
    ivar[100:110, 200:300] = img[100:110, 200:300] = 0.0
    clear = tile.clear_of_objects(
        img.shape, np.array([600.0]), np.array([500.0]), np.array([21.0]), np.array([8.0])
    )
    tile.subtract_local_sky(img, ivar.astype(np.float32), clear)
    cells = img.reshape(30, 40, 30, 40).mean((1, 3))
    clean = clear.reshape(30, 40, 30, 40).all((1, 3))
    clean[2, 5:8] = False
    # The mean of 1600 pixels has a noise of 0.025; the wave's is 0.15, and a
    # 45-pixel Gaussian leaves 20% of a 600-pixel wave (0.030, combined 0.039).
    assert np.std(cells[clean]) < 0.045
    assert abs(np.mean(cells[clean])) < 0.005
    assert not img[100:110, 200:300].any()
    near = np.hypot(xx - 600, yy - 500) < 30
    assert img[near].sum() == pytest.approx(galaxy[near].sum(), abs=4 * near.sum() ** 0.5)


def test_a_trail_that_r_lacks_gets_zero_weight_and_galaxies_keep_theirs():
    """A trail in g is masked with the galaxy on it; a galaxy beside it, one
    that g alone sees, and the noise are not."""
    rng = np.random.default_rng(3)
    side = 1200
    g, r = rng.normal(0.0, 1.0, (2, side, side)).astype(np.float32)
    g[600:640, 100:1100] += 1.0
    yy, xx = np.mgrid[-30:31, -30:31]
    galaxy = 4.0 * np.exp(-np.hypot(xx, yy) / 4.0)
    for x, y, in_r in ((500, 620, 1), (500, 300, 1), (800, 300, 0)):
        g[y - 30 : y + 31, x - 30 : x + 31] += galaxy
        r[y - 30 : y + 31, x - 30 : x + 31] += in_r * galaxy
    ivar = np.ones_like(g)
    ivar[:, 900:920] = 0.0
    masks = tile.lone_light_masks({"r": (r, np.ones_like(r)), "g": (g, ivar)})
    tile.apply_lone_light_mask(masks["g"], ivar)
    assert (ivar[605:635, 130:880] == 0.0).mean() > 0.99
    ivar[580:660] = 1.0
    ivar[:, 900:920] = 1.0
    assert np.all(ivar == 1.0)


def test_lone_light_masks_protects_red_sources_and_grows_across_galaxies():
    """Multi-band lone-light mask spares extended red clusters and compact
    z-only dropouts, grows confirmed ghost seeds across foreground galaxies,
    and masks halos shared by Pan-STARRS i and z2 when r and z lack them."""
    rng = np.random.default_rng(19)
    side = 1200
    r, i, z, z2 = rng.normal(0.0, 1.0, (4, side, side)).astype(np.float32)
    ones = np.ones((side, side), dtype=np.float32)

    # 1. Genuine Subaru z-only ghost strip with a bright foreground galaxy on it.
    z[200:230, 100:900] += 8.0
    yy, xx = np.mgrid[-40:41, -40:41]
    gal = 3.0 * np.exp(-np.hypot(xx, yy) / 8.0)
    r[175:256, 460:541] += 0.5 * gal
    i[175:256, 460:541] += 0.5 * gal
    z[175:256, 460:541] += 0.5 * gal

    # 2. Extended red galaxy cluster: bright in z, also visible in r and i.
    r[600:700, 200:300] += 0.45
    i[600:700, 200:300] += 0.55
    z[600:700, 200:300] += 3.0

    # 3. Extended red source absent in r but confirmed by i and z2.
    i[600:700, 600:700] += 1.0
    z[600:700, 600:700] += 2.0
    z2[600:700, 600:700] += 2.0

    # 4. Compact very red z-only dropout/quasar (4 cells << LONE_AREA).
    z[950:970, 500:520] += 15.0

    # 5. Pan-STARRS star halo shared by i and z2, absent in CFIS r and Subaru z.
    i[800:900, 100:200] += 5.0
    z2[800:900, 100:200] += 5.0

    masks = tile.lone_light_masks(
        {"r": (r, ones), "i": (i, ones), "z": (z, ones), "z2": (z2, ones)}
    )
    mz = masks["z"]
    assert mz[20:23, 12:88].mean() > 0.95
    assert mz[21, 50]
    assert not mz[60:70, 20:30].any()
    assert not mz[60:70, 60:70].any()
    assert not mz[95:97, 50:52].any()
    assert masks["i"][81:89, 11:19].mean() > 0.95
    assert masks["z2"][81:89, 11:19].mean() > 0.95
    assert not masks["i"][60:70, 60:70].any()
    assert not masks["z2"][60:70, 60:70].any()


def test_lone_light_masks_bridges_sliced_trail_dark_strip_and_narrow_ridge():
    """Unified single-band masking handles all three Subaru artifact modes:
    (1) a trail sliced below LONE_AREA by a foreground galaxy over a reference
    pedestal, (2) a negative single-band chip-gap strip (sparing shared
    negative moats), and (3) narrow diagonal two-visit ridges in both
    orientations and corners (sparing axis-aligned strips, large red clusters,
    shared diagonal features, secondary-reference features, and clean sky)."""
    from scipy.ndimage import label

    rng = np.random.default_rng(23)
    side = 1200
    ones = np.ones((side, side), dtype=np.float32)
    r = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)
    g = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)
    i = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)
    z = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)

    # Smooth coadd-sky ripple (~0.06 sigma) plus a +2.5 sigma pedestal in r.
    yg, xg = np.mgrid[:side, :side]
    sky_wave = (
        0.06 * np.sin(2.0 * np.pi * xg / 350.0) * np.cos(2.0 * np.pi * yg / 350.0)
    ).astype(np.float32)
    g += sky_wave
    r += sky_wave + 0.10

    # 1. Short g-only trail sliced cleanly below LONE_AREA on both sides by a
    # foreground galaxy visible equally in r and g (trail + galaxy satisfies
    # g > 4 * r across the galaxy, while seed_ok stays broken around it).
    g[142:152, 120:340] += 2.2
    yy, xx = np.mgrid[-25:26, -25:26]
    fg = np.exp(-0.5 * (xx * xx + yy * yy) / 14.0**2).astype(np.float32)
    r[122:173, 205:256] += 0.18 * fg
    g[122:173, 205:256] += 0.18 * fg

    # 2. Dark chip-gap sky-error strip in z alone, plus a shared negative moat
    # in both r and z that must stay unmasked.
    z[420:460, 120:520] -= 1.2
    r[420:460, 700:1050] -= 1.2
    z[420:460, 700:1050] -= 1.2

    # 3a. Narrow diagonal two-visit trail in g (ori == 0, off-grid negative
    # slope -0.843) whose 10x10 smoothed amplitude stays below 3 sigma.
    d_diag = np.abs((yg - 1150.0) + 0.843 * (xg - 180.0)) / np.hypot(1.0, 0.843)
    along = (xg >= 180) & (xg <= 620)
    g += (1.1 * np.exp(-0.5 * (d_diag / 1.2) ** 2) * along).astype(np.float32)

    # 3b. Steep narrow diagonal trail in g crossing the upper-right corner
    # (ori == 1, off-grid dx/dy = +0.653, midline intercept x4 = 328 > patch4 = 300).
    d_steep = np.abs((xg - 1312.0) - 0.653 * (yg - 600.0)) / np.hypot(1.0, 0.653)
    along_st = (yg >= 20) & (yg <= 400)
    g += (1.1 * np.exp(-0.5 * (d_steep / 1.2) ** 2) * along_st).astype(np.float32)

    # 4a. Shared diagonal ridge in both r and g (must stay unmasked).
    d_shared = np.abs((yg - 720.0) - 0.84 * (xg - 700.0)) / np.hypot(1.0, 0.84)
    along_s = (xg >= 700) & (xg <= 1050)
    shared = (1.6 * np.exp(-0.5 * (d_shared / 1.2) ** 2) * along_s).astype(np.float32)
    r += shared
    g += shared

    # 4b. Diagonal ridge absent in r but confirmed in secondary reference i
    # (must stay unmasked in z).
    d_sec = np.abs((yg - 650.0) - 0.70 * (xg - 620.0)) / np.hypot(1.0, 0.70)
    along_sec = (xg >= 620) & (xg <= 960)
    sec_ridge = (1.5 * np.exp(-0.5 * (d_sec / 1.2) ** 2) * along_sec).astype(np.float32)
    i += sec_ridge
    z += sec_ridge

    # 5. Narrow axis-aligned features in g (90 deg vertical and 0 deg horizontal)
    # and a large bright red cluster in z + r (200x200 px, whose 1-cell
    # smoothing rim exceeds LONE_AREA but stays below LONE_MIN_SEED_FRAC).
    g[60:480, 620:623] += 1.0
    g[560:563, 100:540] += 1.0
    r[850:1050, 70:270] += 0.45
    z[850:1050, 70:270] += 3.0

    masks = tile.lone_light_masks(
        {"r": (r, ones), "g": (g, ones), "i": (i, ones), "z": (z, ones)},
        n_workers=2,
    )
    mg, mz = masks["g"], masks["z"]

    # 1. Confirm seed_ok alone is sliced below LONE_AREA, while bridged mask covers it.
    lg = tile.smooth_light(g, ones)
    lr = tile.smooth_light(r, ones)
    seed_sub = (lg[10:20, 10:40] > 3.0) & (lr[10:20, 10:40] < 1.5)
    lbl_s, n_s = label(seed_sub, np.ones((3, 3)))
    assert n_s >= 2
    assert int(np.bincount(lbl_s.ravel())[1:].max()) < tile.LONE_AREA
    assert mg[14:15, 13:33].mean() > 0.90
    assert mg[14, 23]

    # 2. Dark single-band strip masked; shared negative moat spared.
    assert mz[42:46, 14:50].mean() > 0.95
    assert not mz[42:46, 70:105].any()

    # 3a & 3b. Both narrow diagonal trails caught by ridge detector (absent from 2D).
    m2d_g = tile.lone_light_mask(lg, [lr])
    tx = np.arange(210, 590, 10)
    ty = np.rint(1150.0 - 0.843 * (tx - 180.0)).astype(int)
    assert not m2d_g[ty // 10, tx // 10].any()
    assert mg[ty // 10, tx // 10].mean() > 0.95

    sy_st = np.arange(50, 370, 10)
    sx_st = np.rint(1312.0 + 0.653 * (sy_st - 600.0)).astype(int)
    assert not m2d_g[sy_st // 10, sx_st // 10].any()
    assert mg[sy_st // 10, sx_st // 10].mean() > 0.95

    # 4a & 4b. Shared diagonal ridges spared (both primary r and secondary i).
    sx = np.arange(730, 1020, 10)
    sy = np.rint(720.0 + 0.84 * (sx - 700.0)).astype(int)
    assert not mg[sy // 10, sx // 10].any()
    sx_sec = np.arange(650, 930, 10)
    sy_sec = np.rint(650.0 + 0.70 * (sx_sec - 620.0)).astype(int)
    assert not mz[sy_sec // 10, sx_sec // 10].any()

    # 5. Axis-aligned narrow features, large red cluster, and clean corners spared.
    assert not mg[8:46, 62].any()
    assert not mg[56, 12:52].any()
    assert not mz[85:105, 7:27].any()
    assert not mg[22:38, 10:50].any()
    assert not mz[5:35, 5:60].any()


def test_lone_light_mask_requires_symmetric_quiet_reference():
    """Quiet-reference test is symmetric in sign: a dark moat over a bright
    reference star/bleed is not seeded, nor is a bright patch over a deep
    negative reference hole, while a dark strip on flat reference sky still is."""
    rng = np.random.default_rng(41)
    side = 800
    ones = np.ones((side, side), dtype=np.float32)
    r = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)
    i = rng.normal(0.0, 1.0, (side, side)).astype(np.float32)

    # 1. Dark oversubtraction moat in i directly overlapping a bright star/bleed in r.
    r[100:220, 100:220] += 4.0
    i[100:220, 100:220] -= 1.5

    # 2. Bright patch in i directly overlapping a deep negative hole in r.
    r[100:220, 450:570] -= 4.0
    i[100:220, 450:570] += 1.5

    # 3. Genuine dark sky-subtraction strip in i where r is flat sky.
    i[450:500, 150:550] -= 1.5

    masks = tile.lone_light_masks({"r": (r, ones), "i": (i, ones)})
    mi = masks["i"]
    assert not mi[10:22, 10:22].any()
    assert not mi[10:22, 45:57].any()
    assert mi[46:49, 17:53].mean() > 0.95


def test_lone_light_masks_edge_cases():
    """Public lone_light_masks handles r-only input, non-divisible shapes,
    small images, all-zero weights, constant bands, and NaN pixels at ivar==0."""
    rng = np.random.default_rng(7)
    r_only = rng.normal(0.0, 1.0, (120, 120)).astype(np.float32)
    assert tile.lone_light_masks({"r": (r_only, np.ones_like(r_only))}) == {}

    # Non-divisible shape with NaN at ivar == 0 and a narrow dark strip in g.
    h, w = 415, 427
    r = rng.normal(0.0, 1.0, (h, w)).astype(np.float32)
    g = rng.normal(0.0, 1.0, (h, w)).astype(np.float32)
    iv_r = np.ones((h, w), dtype=np.float32)
    iv_g = np.ones((h, w), dtype=np.float32)
    r[5, 5] = np.nan
    iv_r[5, 5] = 0.0
    g[12, 12] = np.nan
    iv_g[12, 12] = 0.0
    g[150:190, 50:320] -= 3.0
    masks = tile.lone_light_masks({"r": (r, iv_r), "g": (g, iv_g)})
    assert masks["g"].shape == (h // tile.LONE_CELL, w // tile.LONE_CELL)
    assert masks["g"][16:18, 8:29].mean() > 0.95

    # All-zero ivar, constant image, and tiny (< 10 px) arrays return cleanly.
    zeros = np.zeros((100, 100), dtype=np.float32)
    const = np.full((100, 100), 5.0, dtype=np.float32)
    m_z = tile.lone_light_masks({"r": (const, np.ones_like(const)), "g": (zeros, zeros)})
    assert m_z["g"].shape == (10, 10) and not m_z["g"].any()
    tiny = np.ones((8, 8), dtype=np.float32)
    m_t = tile.lone_light_masks({"r": (tiny, tiny), "g": (tiny, tiny)})
    assert m_t["g"].shape == (0, 0)


def test_tractor_process_stamps_lone_light_into_prepared_hsc(
    tmp_path, monkeypatch, caplog
):
    """TractorPhotometry.process() stamps LONE_LIGHT into prepared/hsc_z.pkl
    and prepared/hsc_g.pkl and masks prepared/{z,g}_ivar.npy for band-only
    ghost strips, leaves both coadds without their sky, also in the cosmic rays that
    only Tractor masks, and warns if an aligned prepared hsc_*.pkl is present when
    its band is omitted from photometry.bands."""
    pytest.importorskip("pyarrow")
    from shapepipe.utilities.hsc import AstrometricOffset, HscCoadd

    monkeypatch.setenv("SP_THREADS", "1")
    rng = np.random.default_rng(42)
    tile_dir = tmp_path / "tiles"
    prep_dir = tmp_path / "prepared"
    tile_dir.mkdir()
    prep_dir.mkdir()

    size = 600
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array(
        [[-PIX_SCALE / 3600.0, 0.0], [0.0, PIX_SCALE / 3600.0]]
    )
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()

    r_img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
    z_img = rng.normal(-3.0, 1.0, size=(size, size)).astype(np.float32)
    # Bright z-only ghost strip and dark z-only chip-gap strip (120 cells each).
    z_img[250:280, 100:500] += 8.0
    z_img[50:80, 100:500] -= 8.0

    fits.PrimaryHDU(data=r_img, header=hdr).writeto(tile_dir / "CFIS.123.456.r.fits")
    fits.PrimaryHDU(data=np.ones_like(r_img), header=hdr).writeto(
        tile_dir / "CFIS.123.456.r.weight.fits"
    )
    z_path = tile_dir / "WISHES.123.456.z.fits"
    mhdr = hdr.copy()
    mhdr["MP_BAD"] = 0
    mhdr["MP_CR"] = 3
    mhdr["MP_NO_DATA"] = 8
    cosmic_ray = np.zeros((size, size), dtype=bool)
    cosmic_ray[430:434, 200:210] = True
    mask = np.where(cosmic_ray, 1 << 3, 0).astype(np.int32)
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(data=z_img, header=hdr),
            fits.ImageHDU(data=mask, header=mhdr),
            fits.ImageHDU(data=np.ones((size, size), dtype=np.float32), header=hdr),
        ]
    ).writeto(z_path)

    off = AstrometricOffset(0.0, 0.0, 0.001, 0.001, 0.01, 0.01, 20)
    HscCoadd(z_path).save_prepared(prep_dir / "hsc_z.pkl", off)

    g_img = rng.normal(2.0, 1.0, size=(size, size)).astype(np.float32)
    # Bright g-only trail strip: 30x400 px = 120 cells >= LONE_AREA.
    g_img[120:150, 100:500] += 8.0
    g_path = tile_dir / "calexp-CFIS_123_456.fits"
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(data=g_img, header=hdr),
            fits.ImageHDU(data=mask, header=mhdr),
            fits.ImageHDU(data=np.ones((size, size), dtype=np.float32), header=hdr),
        ]
    ).writeto(g_path)
    HscCoadd(g_path).save_prepared(prep_dir / "hsc_g.pkl", off)

    xs = np.array([250.0, 400.0])
    ys = np.array([265.0, 450.0])
    ra, dec = wcs.all_pix2world(xs, ys, 0)
    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        NUMBER=np.array([1, 2], dtype=np.int64),
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=np.array([22.0, 22.0]),
        FLUX_RADIUS=np.array([3.0, 3.0]),
        FLAGS=np.zeros(2, dtype=np.int32),
    )

    psf = np.broadcast_to(_gaussian_psf(21, 1.8), (tile.PSF_CELLS**2, 21, 21)).copy()
    TractorPhotometry(
        det_path, "123.456", [tile_dir], tmp_path / "out.parquet",
        bands=("r", "g", "z"), backend="cpu", prepared_dir=prep_dir,
    ).process(psf_override={"r": psf, "g": psf, "z": psf})

    for band, row_slice in (("z", slice(255, 275)), ("g", slice(125, 145))):
        reloaded = HscCoadd.load_prepared(prep_dir / f"hsc_{band}.pkl")
        assert tile.LONE_MASK_PLANE in reloaded.mask_bits
        bit = 1 << reloaded.mask_bits[tile.LONE_MASK_PLANE]
        assert ((reloaded.mask[row_slice, 130:470] & bit) != 0).mean() > 0.95
        if band == "z":
            assert ((reloaded.mask[55:75, 130:470] & bit) != 0).mean() > 0.95
        assert ((reloaded.mask[400:500, 100:500] & bit) == 0).all()

        band_ivar = np.load(prep_dir / f"{band}_ivar.npy")
        assert (band_ivar[row_slice, 130:470] == 0.0).mean() > 0.95
        if band == "z":
            assert (band_ivar[55:75, 130:470] == 0.0).mean() > 0.95
        np.testing.assert_array_equal(
            band_ivar[400:500, 100:500] == 0.0, cosmic_ray[400:500, 100:500]
        )

        # The shape fit's stamps are the photometry's but for its local sky.
        seen = band_ivar > 0.0
        photometry = np.load(prep_dir / f"{band}_image.npy")
        np.testing.assert_allclose(reloaded.image[seen], photometry[seen], atol=0.1)
        assert abs(np.median(reloaded.image[seen])) < 0.05
        sky = {"z": z_img, "g": g_img}[band] - reloaded.image
        np.testing.assert_allclose(sky[cosmic_ray], sky[429, 205], atol=0.01)
        assert np.all(photometry[cosmic_ray] == 0.0)

    caplog.clear()
    with caplog.at_level(logging.WARNING):
        TractorPhotometry(
            det_path, "123.456", [tile_dir], tmp_path / "out_r.parquet",
            bands=("r",), backend="cpu", prepared_dir=prep_dir,
        ).process(psf_override={"r": psf})
    assert any("not stamped with LONE_LIGHT" in rec.message for rec in caplog.records)


@pytest.mark.parametrize("stars", [True, False])
def test_subaru_has_the_psf_of_its_chips_at_each_place(tmp_path, monkeypatch, stars):
    """The fit finds each object's own among the many PSFs of a Subaru coadd, and
    leaves a tile without stars unfitted."""
    pq = pytest.importorskip("pyarrow.parquet")
    from shapepipe.utilities.hsc import AstrometricOffset, HscCoadd

    size, flux = 1200, 4000.0
    wcs = WCS(naxis=2)
    wcs.wcs.crpix, wcs.wcs.crval = [size / 2, size / 2], [180.0, 30.0]
    wcs.wcs.cd = np.diag([-PIX_SCALE / 3600, PIX_SCALE / 3600])
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    header = wcs.to_header()
    rng = np.random.default_rng(5)
    y, x = (at.ravel() + 0.0 for at in np.mgrid[100:1200:200, 100:1200:200])
    sharp, wide = (_gaussian_psf(41, sigma) for sigma in (1.8, 2.6))
    r, z = rng.normal(size=(2, size, size)).astype(np.float32)
    for col, row in zip(x.astype(int), y.astype(int)):
        box = slice(row - 20, row + 21), slice(col - 20, col + 21)
        r[box] += flux * sharp
        z[box] += flux * (sharp if col < size / 2 else wide)
    ones = np.ones_like(r)
    fits.writeto(tmp_path / "CFIS.123.456.r.fits", r, header)
    fits.writeto(tmp_path / "CFIS.123.456.r.weight.fits", ones, header)
    path = tmp_path / "WISHES.123.456.z.fits"
    planes = {**header, "MP_BAD": 0, "MP_CR": 3, "MP_NO_DATA": 8}
    fits.HDUList([
        fits.PrimaryHDU(), fits.ImageHDU(z, header),
        fits.ImageHDU(np.zeros((size, size), np.int32), fits.Header(planes)),
        fits.ImageHDU(ones, header),
    ]).writeto(path)
    HscCoadd(path).save_prepared(
        tmp_path / "hsc_z.pkl", AstrometricOffset(0.0, 0.0, 0.001, 0.001, 0.01, 0.01, 20)
    )
    cells = rng.integers(0, 400, (75, 75))
    cells[:, 75 // 2 + 1:] += 400
    monkeypatch.setattr(HscCoadd, "has_psf", True)
    monkeypatch.setattr(HscCoadd, "psf_map", lambda self, side: (
        np.repeat(np.array([sharp, wide], np.float32), 400, axis=0), cells))

    ra, dec = wcs.all_pix2world(x, y, 0)
    n = len(x)
    np.savez(
        tmp_path / "det.npz", NUMBER=np.arange(1, n + 1), XWIN_WORLD=ra, YWIN_WORLD=dec,
        MAG_AUTO=np.full(n, 19.5 if stars else 23.0),
        FLUX_RADIUS=np.full(n, 2.1 if stars else 4.0),
        FLAGS=np.zeros(n, np.int32), STAR_FLAG=np.full(n, stars),
    )
    out = tmp_path / "out.parquet"
    meta = TractorPhotometry(
        tmp_path / "det.npz", "123.456", [tmp_path], out, bands=("r", "z"),
        backend="cpu", prepared_dir=tmp_path,
    ).process()
    found = pq.read_table(out).to_pandas()
    assert found.OK_z.all() == stars and found.OK_z.any() == stars
    if stars:
        assert meta["band_info"]["z"]["psf_source"] == "visits"
        ratio = found.FLUX_z / found.FLUX_r
        np.testing.assert_allclose(ratio, np.median(ratio), rtol=0.03)


@pytest.mark.parametrize("backend, n_workers", [("cpu", 1), ("cpu", 2)])
@pytest.mark.parametrize("sky, sky_refit_sigma", [(False, 5.0), (True, None)])
def test_a_fitted_sky_leaves_the_gaap_fluxes(
        backend, n_workers, sky, sky_refit_sigma):
    """Objects on flat stray light have the GAaP flux they have without it,
    whether the sky is fitted for all or in the refit of the flagged ones."""
    rng = np.random.default_rng(78)
    height, width, n_bands = 128, 192, 2
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.6)])
    psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(32))
    clean = rng.normal(0.0, 1.0, size=(n_bands, height, width)).astype(
        np.float32)
    theta = np.array([[0.0, 0.0, np.log(2.0), 1.2, 0.05, -0.05]],
                     dtype=np.float32)
    stamp = _render_scene(theta, np.array([[400.0, 500.0]], dtype=np.float32),
                          [16.0], [16.0], psf_k, 32)
    x, y = np.array([40.2, 92.4, 150.6]), np.array([64.1, 64.3, 63.8])
    for ix, iy in zip(np.round(x).astype(int) - 16, np.round(y).astype(int) - 16):
        clean[:, iy : iy + 32, ix : ix + 32] += stamp
    ivar = np.ones_like(clean)
    # Masked pixels: beside the first object they keep their light, stray light
    # included, as in the HSC images; beside the second they are blank.
    ivar[:, 64:68, 42:46] = 0.0
    ivar[:, 74:76, 96:98] = 0.0
    clean[:, 74:76, 96:98] = 0.0
    stray = clean.copy()
    stray[1, 30:100, 8:124] += 5.0
    stray[:, 74:76, 96:98] = 0.0

    def gaap(img, **kwargs):
        return fit_tile_arrays(
            img, ivar, psfs, np.tile(np.arange(len(img)), (3, 1)), x, y,
            np.full(3, 21.5), np.full(3, 2.5), fr_star=1.8,
            noise_corr=np.ones(n_bands, dtype=np.float32), backend=backend,
            n_workers=n_workers, **kwargs)[0]

    truth = gaap(clean)
    fitted = gaap(stray, sky=sky, sky_refit_sigma=sky_refit_sigma)
    left = gaap(stray)["gaap"] - truth["gaap"]
    assert np.all(left[:2, 1] > 30.0 * truth["gaap_err"][:2, 1])
    np.testing.assert_array_less(
        np.abs(fitted["gaap"] - truth["gaap"]), 3.0 * truth["gaap_err"])
    if not sky:
        np.testing.assert_array_equal(fitted["gaap"][2], truth["gaap"][2])


def test_a_band_without_data_on_the_galaxy_is_not_measured():
    """A band is measured where it has data on most of the galaxy's light: a
    hole over the centre, with the rim left, fails it; a hole beside it does
    not, and the other band is unaffected."""
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.0)])
    psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(32))
    img = np.random.default_rng(5).normal(size=(2, 64, 200)).astype(np.float32)
    ivar = np.ones_like(img)
    x, y = np.array([32.0, 96.0, 160.0]), np.full(3, 32.0)
    fluxes = np.array([400.0, 600.0], dtype=np.float32)
    theta = np.array([[0.0, 0.0, np.log(2.0), 1.2, 0.05, -0.05]], np.float32)
    stamp = _render_scene(theta, fluxes[None], [16.0], [16.0], psf_k, 32)
    for xi in (32, 96, 160):
        img[:, 16:48, xi - 16 : xi + 16] += stamp
    ivar[1, 26:39, 26:39] = 0.0
    ivar[1, 26:39, 100:113] = 0.0
    img[ivar == 0] = 0.0

    raw, _ = fit_tile_arrays(
        img, ivar, psfs, np.tile(np.arange(len(img)), (3, 1)), x, y,
        np.full(3, 21.5), np.full(3, 2.5), fr_star=1.8,
        noise_corr=np.ones(2, dtype=np.float32), backend="cpu",
    )
    assert raw["npix"][0, 1] > 0
    np.testing.assert_array_equal(
        raw["ok"], [[True, False], [True, True], [True, True]])
    assert 0.0 < raw["fracmasked"][1, 1] < MAX_FRACMASKED
    assert np.isnan(raw["sw"][0, 1]) and np.isfinite(raw["sw"][0, 0])


@pytest.mark.parametrize("backend, n_workers", [("cpu", 1), ("cpu", 2)])
def test_a_sky_brighter_than_the_object_is_not_taken_off_gaap(backend, n_workers):
    """Where the refit's sky would turn GAaP fluxes significantly negative, the
    object keeps those of the first fit, in all bands."""
    rng = np.random.default_rng(79)
    height, width, n_bands = 128, 128, 2
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.6)])
    psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(32))
    img = rng.normal(0.0, 1.0, size=(n_bands, height, width)).astype(np.float32)
    theta = np.array([[0.0, 0.0, np.log(2.0), 1.2, 0.05, -0.05]],
                     dtype=np.float32)
    stamp = _render_scene(theta, np.array([[400.0, 500.0]], dtype=np.float32),
                          [16.0], [16.0], psf_k, 32)
    x, y = np.array([40.2, 88.6]), np.array([64.1, 64.3])
    for ix, iy in zip(np.round(x).astype(int) - 16, np.round(y).astype(int) - 16):
        img[:, iy : iy + 32, ix : ix + 32] += stamp
    # Stray light around the first object that leaves a hole at its place.
    yy, xx = np.mgrid[:height, :width]
    img[1, (np.hypot(xx - x[0], yy - y[0]) > 12.0) & (xx < 64)] += 20.0

    def fit(**kwargs):
        return fit_tile_arrays(
            img, np.ones_like(img), psfs, np.tile(np.arange(n_bands), (2, 1)),
            x, y, np.full(2, 21.5), np.full(2, 2.5), fr_star=1.8,
            noise_corr=np.ones(n_bands, dtype=np.float32), backend=backend,
            n_workers=n_workers, **kwargs)[0]

    first, refit = fit(), fit(sky_refit_sigma=5.0)
    everywhere = fit(sky=True)
    assert abs(first["skysig"][0, 1]) > 5.0
    assert everywhere["gaap"][0, 1] < -3.0 * everywhere["gaap_err"][0, 1]
    for col in ("gaap", "gaap_err", "flux", "ferr", "sw", "sw_err", "re_arcsec"):
        np.testing.assert_array_equal(refit[col], first[col])


def test_streaming_stamp_extraction_and_blend_priority():
    """Chunked stamp extraction matches full-tile padding; BLEND_ID wins."""
    rng = np.random.default_rng(11)
    img = rng.standard_normal((2, 80, 90)).astype(np.float32)
    ivar = np.abs(rng.standard_normal((2, 80, 90))).astype(np.float32) + 0.1
    corners = np.array(
        [[-5, -4], [0, 0], [30, 25], [70, 60]], dtype=np.int64
    )
    stamp_s = 32

    d_stream, v_stream = scenes.extract_chunk_stamps(
        img, ivar, corners, stamp_s
    )
    pad = stamp_s
    ip = np.pad(img, ((0, 0), (pad, pad), (pad, pad)))
    vp = np.pad(ivar, ((0, 0), (pad, pad), (pad, pad)))
    for i, (xl, yl) in enumerate(corners):
        sy = slice(yl + pad, yl + pad + stamp_s)
        sx = slice(xl + pad, xl + pad + stamp_s)
        np.testing.assert_array_equal(d_stream[i], ip[:, sy, sx])
        np.testing.assert_array_equal(v_stream[i], vp[:, sy, sx])

    x = np.full(21, 45.0) + rng.uniform(-5.0, 5.0, size=21)
    y = np.full(21, 40.0) + rng.uniform(-5.0, 5.0, size=21)
    x[0], y[0] = 45.0, 40.0
    rmag = np.linspace(19.0, 25.0, 21)
    rmag[0] = 22.0
    blend_id = np.zeros(21, dtype=np.int64)
    blend_id[0] = 77
    blend_id[20] = 77
    bks = scenes.plan_scenes(
        x,
        y,
        rmag,
        np.full(21, 32, dtype=np.int32),
        targets=np.array([0]),
        blend_id=blend_id,
    )
    assert len(bks) == 1
    bk = bks[0]
    assert bk.K == 16
    assert bk.dropped[0]
    assert 20 in bk.nbr[0]


def test_end_to_end_tractor_runner_and_parquet_contract(
    tmp_path: Path, monkeypatch
):
    """Run TractorPhotometry end-to-end on synthetic FITS tiles."""
    pytest.importorskip("pyarrow")
    monkeypatch.setenv("SP_THREADS", "1")
    rng = np.random.default_rng(55)
    tile_dir = tmp_path / "tiles"
    tile_dir.mkdir()
    out_dir = tmp_path / "out"
    out_dir.mkdir()

    size = 256
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array(
        [[-PIX_SCALE / 3600.0, 0.0], [0.0, PIX_SCALE / 3600.0]]
    )
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()

    n_star, n_gal = 20, 6
    n_tot = n_star + n_gal
    xs = rng.uniform(30.0, size - 30.0, size=n_tot)
    ys = rng.uniform(30.0, size - 30.0, size=n_tot)
    ra, dec = wcs.all_pix2world(xs, ys, 0)

    is_star = np.zeros(n_tot, dtype=bool)
    is_star[:n_star] = True
    mag_auto = np.where(is_star, rng.uniform(18.5, 20.5, size=n_tot), 21.5)
    flux_rad = np.where(is_star, 2.0, 3.2)

    for b, fname, sig in (
        ("r", "CFIS.123.456.r.fits", 1.8),
        ("i", "PSS.DR4gold.123.456.i.fits", 2.4),
    ):
        img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
        psf = _gaussian_psf(21, sig)
        for idx in range(n_tot):
            amp = 10.0 ** (-0.4 * (mag_auto[idx] - BAND_ZP[b]))
            ix, iy = int(round(xs[idx])), int(round(ys[idx]))
            stamp = (
                psf * amp
                if is_star[idx]
                else _gaussian_psf(21, sig * 1.3) * amp
            )
            img[iy - 10 : iy + 11, ix - 10 : ix + 11] += stamp
        fits.PrimaryHDU(data=img, header=hdr).writeto(tile_dir / fname)
        wname = fname.replace(".fits", ".weight.fits")
        fits.PrimaryHDU(data=np.ones_like(img), header=hdr).writeto(
            tile_dir / wname
        )

    det_path = tmp_path / "sexcat-123-456.fits"
    cols = [
        fits.Column(name="NUMBER", format="J", array=np.arange(1, n_tot + 1)),
        fits.Column(name="XWIN_WORLD", format="D", array=ra),
        fits.Column(name="YWIN_WORLD", format="D", array=dec),
        fits.Column(name="MAG_AUTO", format="E", array=mag_auto),
        fits.Column(name="FLUX_RADIUS", format="E", array=flux_rad),
        fits.Column(
            name="FLAGS", format="I", array=np.zeros(n_tot, dtype=np.int16)
        ),
        fits.Column(name="STAR_FLAG", format="L", array=is_star),
        fits.Column(
            name="BLEND_ID", format="J", array=np.zeros(n_tot, dtype=np.int32)
        ),
    ]
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS"),
        ]
    ).writeto(det_path)

    # A band the tile lacks stops it before anything is measured.
    with pytest.raises(FileNotFoundError, match="123.456 has no g-band image"):
        TractorPhotometry(
            det_cat_path=det_path,
            tile_id="-123-456",
            band_dirs=[tile_dir],
            output_path=out_dir / "tractor_phot-123-456.parquet",
            bands=("g", "r", "i"),
            backend="cpu",
            w_log=logging.getLogger("test_tractor"),
        ).process()
    assert not list(out_dir.iterdir())

    TractorPhotometry(
        det_cat_path=det_path,
        tile_id="-123-456",
        band_dirs=[tile_dir],
        output_path=out_dir / "tractor_phot-123-456.parquet",
        bands=("r", "i"),
        backend="cpu",
        w_log=logging.getLogger("test_tractor"),
    ).process()

    out_pq = out_dir / "tractor_phot-123-456.parquet"
    assert out_pq.exists()
    tbl, meta = calibration.read_tractor_parquet(out_pq)
    assert list(tbl.keys()) == calibration.expected_columns()
    assert len(tbl["OBJECT_ID"]) == n_tot
    expected_ids = OBJECT_ID_OFFSET + 123456 * 10**6 + np.arange(1, n_tot + 1)
    np.testing.assert_array_equal(tbl["OBJECT_ID"], expected_ids)
    assert tbl["OK_r"].all() and tbl["OK_i"].all()
    for missing_b in ("u", "g", "z", "z2"):
        assert not tbl[f"OK_{missing_b}"].any()
        assert np.isnan(tbl[f"FLUX_{missing_b}"]).all()
    assert meta["bands_present"] == ["r", "i"]
    assert 1.0 <= meta["ZPCORR_r"] <= 1.15
    assert meta["ZPCORR_r"] == pytest.approx(
        meta["band_info"]["r"]["psf_wing_corr"]
    )

    # An object inside the map gets no fit; the others keep theirs.
    healsparse = pytest.importorskip("healsparse")
    smap = healsparse.HealSparseMap.make_empty(32, 131072, bool)
    smap.update_values_pos(ra[-1:], dec[-1:], np.array([True]), lonlat=True)
    smap.write(str(tmp_path / "manual.hsp"))
    TractorPhotometry(
        det_cat_path=det_path,
        tile_id="-123-456",
        band_dirs=[tile_dir],
        output_path=out_pq,
        bands=("r", "i"),
        backend="cpu",
        unfitted_map=tmp_path / "manual.hsp",
    ).process()
    masked, _ = calibration.read_tractor_parquet(out_pq)
    np.testing.assert_array_equal(masked["OK_r"], np.arange(n_tot) < n_tot - 1)
    assert masked["TRACTOR_FLAGS"][-1] & FLAG_NOT_FITTED
    np.testing.assert_allclose(
        masked["FLUX_r"][:-1], tbl["FLUX_r"][:-1], rtol=1e-5
    )


def _starless_tile(tmp_path, n_objects):
    """One r-band tile and a catalogue of ``n_objects``, none of them a star."""
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [64.0, 64.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIX_SCALE, 0.0], [0.0, PIX_SCALE]]) / 3600.0
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    img = np.random.default_rng(1).normal(size=(128, 128)).astype(np.float32)
    for name, data in (("", img), (".weight", np.ones_like(img))):
        fits.PrimaryHDU(data, wcs.to_header()).writeto(
            tmp_path / f"CFIS.123.456.r{name}.fits")
    xy = np.linspace(40.0, 90.0, n_objects)
    ra, dec = wcs.all_pix2world(xy, xy, 0) if n_objects else (xy, xy)
    det = tmp_path / "det.npz"
    np.savez(det, NUMBER=np.arange(1, n_objects + 1), XWIN_WORLD=ra,
             YWIN_WORLD=dec, MAG_AUTO=np.full(n_objects, 23.0),
             FLUX_RADIUS=np.full(n_objects, 4.0),
             STAR_FLAG=np.zeros(n_objects, bool))
    return det


@pytest.mark.parametrize("n_objects", [0, 3])
def test_a_tile_without_psf_stars_keeps_its_rows_unfitted(tmp_path, n_objects):
    """An empty or starless tile writes its rows with no photometry, so its
    shapes still reach the final catalogue."""
    det = _starless_tile(tmp_path, n_objects)
    out = tmp_path / "phot.parquet"
    TractorPhotometry(
        det, "123.456", [tmp_path], out, bands=("r",), backend="cpu"
    ).process()
    table, _ = calibration.read_tractor_parquet(out)
    assert len(table["OBJECT_ID"]) == n_objects
    assert not table["OK_r"].any()
    assert (table["TRACTOR_FLAGS"] == FLAG_NOT_FITTED).all()


def _runner_config(**options):
    class _Cfg(configparser.ConfigParser):
        def getexpanded(self, sec, opt):
            return self.get(sec, opt)

    kernel = Path(__file__).resolve().parents[2] / "workflow/config/cfis/gauss_3.0_7x7.conv"
    cfg = _Cfg()
    cfg["TILE_PHOTOMETRY_RUNNER"] = {
        "PSF_MODEL": "fake",
        "KERNEL_FILE": str(kernel),
        "THRESHOLD": "1.0",
        "MIN_AREA": "3",
        "SKY_MESH": "64",
        "SKY_FILTER": "3",
        "PSF_FILTERED_THRESHOLD": "4.0",
        "GAIA_STAR_CAT": "",
        "CCD_SIZE": "0,128,0,128",
        **options,
    }
    return cfg


def _tile_photometry_inputs(tmp_path):
    """Return input_file_list for tile_photometry_runner on a synthetic r tile."""
    from sqlitedict import SqliteDict

    headers = tmp_path / "log_exp_headers-123-456.sqlite"
    with SqliteDict(str(headers), autocommit=True):
        pass
    exp_numbers = tmp_path / "exp_numbers-123-456.txt"
    exp_numbers.write_text("")
    return [
        str(tmp_path / "CFIS.123.456.r.fits"),
        str(tmp_path / "CFIS.123.456.r.weight.fits"),
        str(headers),
        str(exp_numbers),
    ]


@pytest.mark.parametrize("server", [False, True])
def test_a_tile_without_psf_stars_warns_and_says_so_in_its_metadata(
        tmp_path, monkeypatch, caplog, server):
    from shapepipe.modules.jax_psf_package import gpu_server
    from shapepipe.modules.make_cat_package.make_cat import save_tile_table

    _starless_tile(tmp_path, 3)
    inputs = _tile_photometry_inputs(tmp_path)
    prep_dir = tmp_path / "prepared"
    if server:
        monkeypatch.setenv("SP_JAX_SERVER", "/server.sock")
        monkeypatch.setattr(
            gpu_server, "submit_to_server",
            lambda _sock, req: gpu_server._dispatch_request(req))
    log = logging.getLogger("test_tractor")
    tile_photometry_runner(
        inputs, {"output": str(tmp_path)}, "-123-456",
        _runner_config(
            BAND_DIRS=str(tmp_path), BANDS="r", PREPARED_DIR=str(prep_dir)
        ),
        "TILE_PHOTOMETRY_RUNNER", log)
    (warning,) = [r for r in caplog.records if r.levelname == "WARNING"]
    assert "tile 123.456 has no PSF star" in warning.getMessage()
    tbl, _ = calibration.read_tractor_parquet(
        tmp_path / "tractor_phot-123-456.parquet")
    attrs = save_tile_table(
        {"NUMBER": np.arange(1, len(tbl["OBJECT_ID"]) + 1)},
        str(tmp_path / "tractor_phot-123-456.parquet"), "-123-456", log)
    assert attrs == {"PHOTOMETRY_BANDS": "", "PHOTOMETRY_PSF_STARS": 0}


@pytest.mark.parametrize("server", [False, True])
def test_z_that_cant_be_aligned_still_has_photometry(tmp_path, monkeypatch, server):
    """Too few galaxies align z for the shapes; Tractor reads it all the same."""
    from shapepipe.modules.jax_psf_package import gpu_server
    from shapepipe.utilities.hsc import HscCoadd, TooFewMatches

    _starless_tile(tmp_path, 3)
    grid = fits.getheader(tmp_path / "CFIS.123.456.r.fits")
    noise = np.random.default_rng(2).normal(size=(128, 128)).astype(np.float32)
    fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(noise, grid),
        fits.ImageHDU(np.zeros((128, 128), np.int32), fits.Header({"MP_BAD": 0})),
        fits.ImageHDU(np.ones((128, 128), np.float32)),
    ]).writeto(tmp_path / tile.band_filenames("123.456", "z")[0])
    if server:
        monkeypatch.setenv("SP_JAX_SERVER", "/server.sock")
        monkeypatch.setattr(
            gpu_server, "submit_to_server",
            lambda _sock, req: gpu_server._dispatch_request(req))
    tile_photometry_runner(
        _tile_photometry_inputs(tmp_path), {"output": str(tmp_path)}, "-123-456",
        _runner_config(
            BAND_DIRS=str(tmp_path), BANDS="r,z", HSC_Z_DIR=str(tmp_path),
            PREPARED_DIR=str(tmp_path / "prepared")),
        "TILE_PHOTOMETRY_RUNNER", logging.getLogger("test_tractor"))
    with pytest.raises(TooFewMatches):
        HscCoadd.load_prepared(tmp_path / "prepared" / "hsc_z.pkl")
    table, _ = calibration.read_tractor_parquet(
        tmp_path / "tractor_phot-123-456.parquet")
    assert "OK_z" in table


@pytest.mark.parametrize("backend", ["auto", "gpu"])
def test_the_server_runs_tractor_where_the_run_asked(
        tmp_path, monkeypatch, backend):
    """Through the server as without it, auto runs on the CPU where JAX sees
    no GPU, and gpu fails there."""
    import jax

    from shapepipe.modules.jax_psf_package import gpu_server

    _starless_tile(tmp_path, 3)
    inputs = _tile_photometry_inputs(tmp_path)
    monkeypatch.setenv("SP_JAX_SERVER", "/server.sock")
    monkeypatch.setattr(
        gpu_server, "submit_to_server",
        lambda _sock, req: gpu_server._dispatch_request(req))
    run = lambda: tile_photometry_runner(  # noqa: E731
        inputs, {"output": str(tmp_path)}, "-123-456",
        _runner_config(
            BAND_DIRS=str(tmp_path), BANDS="r", BACKEND=backend,
            PREPARED_DIR=str(tmp_path / "prepared")),
        "TILE_PHOTOMETRY_RUNNER", logging.getLogger("test_tractor"))
    if backend == "gpu" and jax.default_backend() != "gpu":
        with pytest.raises(RuntimeError, match="no JAX GPU device"):
            run()
        return
    run()
    _, meta = calibration.read_tractor_parquet(
        tmp_path / "tractor_phot-123-456.parquet")
    assert meta["backend"] == f"jax_{jax.default_backend()}"


def test_negative_failure_injections(tmp_path: Path):
    """Mismatched WCS grid, empty BAND_DIRS, and missing columns must fail."""
    h0 = fits.Header(
        dict(
            NAXIS1=100,
            NAXIS2=100,
            CRPIX1=50.0,
            CRPIX2=50.0,
            CRVAL1=10.0,
            CRVAL2=20.0,
            CD1_1=-5e-5,
            CD2_2=5e-5,
        )
    )
    h1 = h0.copy()
    h1["CRVAL1"] = 10.1
    assert tile.same_grid(h0, h0)
    assert not tile.same_grid(h0, h1)

    with pytest.raises(ValueError, match="Missing required Tractor columns"):
        calibration.write_tractor_parquet(
            tmp_path / "bad.parquet", {"OBJECT_ID": np.array([1])}
        )

    _starless_tile(tmp_path, 3)
    inputs = _tile_photometry_inputs(tmp_path)
    with pytest.raises(ValueError, match="BAND_DIRS"):
        tile_photometry_runner(
            inputs,
            {"output": str(tmp_path)},
            "-123-456",
            _runner_config(BAND_DIRS="", BANDS="r"),
            "TILE_PHOTOMETRY_RUNNER",
            logging.getLogger("test_tractor"),
        )


def test_counts_to_ujy_and_extinction_coefficients():
    """Verify exact AB zero-point and dereddening conversion."""
    ext = np.array([0.0, 0.25], dtype=np.float32)
    fac_r = calibration.counts_to_ujy_factor("r", ext, zpcorr=1.05)
    np.testing.assert_allclose(
        fac_r[0], 10.0 ** (-0.4 * (30.0 - 23.9)) * 1.05, rtol=1e-12
    )
    np.testing.assert_allclose(
        fac_r[1] / fac_r[0], 10.0 ** (0.4 * 0.25), rtol=1e-6
    )
    assert BAND_ZP["g"] == 27.0
    assert BAND_ZP["z"] == 27.0
    assert BAND_ZP["z2"] == 30.0
    ebv = np.array([0.05], dtype=np.float32)
    ext_map = tile.extinction_per_band(ebv, BANDS)
    for b in BANDS:
        np.testing.assert_allclose(
            ext_map[b][0], 0.05 * EXT_COEFF[b], rtol=1e-6
        )


def test_lookup_ebv_reads_healpix_table(tmp_path: Path):
    """Verify HEALPix E(B-V) interpolation returns per-object shape (N,)."""
    pytest.importorskip("hpgeom")
    nside = 16
    npix = 12 * nside * nside
    # Pack into standard 1024-per-row HEALPix FITS table like sfd_ebv.fits.
    vals = np.full(npix, 0.042, dtype=">f4").reshape(-1, 1024)
    col = fits.Column(name="T", format="1024E", array=vals)
    hdu = fits.BinTableHDU.from_columns([col])
    hdu.header["NSIDE"] = nside
    hdu.header["ORDERING"] = "RING"
    dust_path = tmp_path / "const_ebv.fits"
    fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(dust_path)

    ra = np.array([10.0, 120.5, 250.2, 315.7, 45.0, 200.0])
    dec = np.array([25.0, 40.0, 55.0, 30.0, 15.0, 60.0])
    ebv = tile.lookup_ebv(ra, dec, dust_path, scale=0.86)
    assert ebv.shape == ra.shape
    np.testing.assert_allclose(ebv, 0.86 * 0.042, rtol=1e-5)


def test_hypothesis_streaming_stamps_and_counts_scaling():
    """Seeded property check on stamp extraction and AB flux scaling."""
    from hypothesis import given, settings
    from hypothesis import strategies as st

    @settings(max_examples=20, derandomize=True, deadline=None)
    @given(
        xl=st.integers(min_value=-20, max_value=70),
        yl=st.integers(min_value=-20, max_value=70),
        ext=st.floats(min_value=0.0, max_value=2.0),
        zpc=st.floats(min_value=0.5, max_value=2.0),
    )
    def _prop(xl, yl, ext, zpc):
        rng = np.random.default_rng(0)
        img = rng.standard_normal((2, 64, 64)).astype(np.float32)
        iv = np.ones_like(img)
        s = 32
        d_s, v_s = scenes.extract_chunk_stamps(
            img, iv, np.array([[xl, yl]], dtype=np.int64), s
        )
        pad = s + 16
        ip = np.pad(img, ((0, 0), (pad, pad), (pad, pad)))
        vp = np.pad(iv, ((0, 0), (pad, pad), (pad, pad)))
        sy = slice(yl + pad, yl + pad + s)
        sx = slice(xl + pad, xl + pad + s)
        np.testing.assert_array_equal(d_s[0], ip[:, sy, sx])
        np.testing.assert_array_equal(v_s[0], vp[:, sy, sx])

        f1 = calibration.counts_to_ujy_factor("r", np.array([ext]), zpcorr=zpc)
        f0 = calibration.counts_to_ujy_factor("r", np.array([0.0]), zpcorr=1.0)
        np.testing.assert_allclose(
            f1 / f0, (10.0 ** (0.4 * ext)) * zpc, rtol=1e-6
        )

    _prop()


def test_bright_bcg_buffer_recovers_faint_cluster_member():
    """Bright BCG 56 px away promotes stamp to S=96 and fixes wing bias."""
    n_bands = 2
    size = 240
    psfs = np.stack(
        [_gaussian_psf(sigma=1.8), _gaussian_psf(sigma=2.2)], axis=0
    )

    # Target at (100, 120) (faint blue) and bright red BCG at (156, 120),
    # 56 px (~10.4") away: well outside a default 32 px stamp.
    x = np.array([100.0, 156.0], dtype=np.float64)
    y = np.array([120.0, 120.0], dtype=np.float64)
    rmag = np.array([23.2, 17.5], dtype=np.float64)
    fr = np.array([2.5, 16.0], dtype=np.float64)

    bks = scenes.plan_scenes(
        x,
        y,
        rmag,
        scenes.stamp_size(rmag, fr),
        targets=np.array([0]),
        re_pix=fr,
    )
    assert len(bks) == 1
    bk = bks[0]
    assert bk.S == 96
    assert bk.K == 2
    assert 1 in bk.nbr[0]
    assert bk.free[0, 0]
    assert bk.free[0, 1]

    # Compact bright star (re=2 px) does NOT trigger S=96 promotion.
    bks_star = scenes.plan_scenes(
        x,
        y,
        rmag,
        scenes.stamp_size(rmag, np.array([2.5, 2.0])),
        targets=np.array([0]),
        re_pix=np.array([2.5, 2.0]),
    )
    assert bks_star[0].S == 32

    # Render target + extended n=4 BCG onto tile and recover target colour.
    s_full = 96
    fft_n = jax_backend.fft_size(s_full)
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)

    th_t = np.array([0.0, 0.0, np.log(2.5), 1.0, 0.0, 0.0], dtype=np.float32)
    th_b = np.array([0.0, 0.0, np.log(16.0), 4.0, 0.0, 0.0], dtype=np.float32)
    f_tgt = np.array([80.0, 80.0], dtype=np.float32)
    f_bcg = np.array([8000.0, 24000.0], dtype=np.float32)

    img = np.zeros((n_bands, size, size), dtype=np.float32)
    x_lo, y_lo = int(bk.corner[0, 0]), int(bk.corner[0, 1])
    img[:, y_lo : y_lo + s_full, x_lo : x_lo + s_full] = _render_scene(
        [th_t, th_b],
        [f_tgt, f_bcg],
        [48.0, 104.0],
        [48.0, 48.0],
        psf_k[0],
        s_full,
    )
    ivar = np.full_like(img, 100.0)
    cells = np.tile(np.arange(len(psfs)), (2, 1))

    raw, _ = fit_tile_arrays(
        img,
        ivar,
        psfs,
        cells,
        x,
        y,
        rmag,
        fr,
        fr_star=1.8,
        noise_corr=np.ones(n_bands, dtype=np.float32),
        targets=np.array([0]),
        backend="cpu",
    )
    col_err = abs(
        -2.5 * np.log10(raw["flux"][0, 0] / raw["flux"][0, 1])
        - (-2.5 * np.log10(f_tgt[0] / f_tgt[1]))
    )
    assert col_err < 0.03


def test_psf_wing_correction_recovers_moffat_wings():
    """Outer sky ring + wing correction restores Moffat total star flux."""
    size = 480
    img = np.zeros((size, size), dtype=np.float32)
    ivar = np.ones((size, size), dtype=np.float32)

    # Broad Moffat (beta=2.5, FWHM~6.2 px = 1.15") matching Pan-STARRS i.
    beta = 2.5
    fwhm = 6.2
    alpha = fwhm / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    yy, xx = np.mgrid[0:size, 0:size]
    xs, ys = [], []
    for sx in (90.0, 190.0, 290.0, 390.0):
        for sy in (90.0, 240.0, 390.0):
            r2 = (xx - sx) ** 2 + (yy - sy) ** 2
            prof = (1.0 + r2 / (alpha * alpha)) ** (-beta)
            norm = np.pi * alpha * alpha / (beta - 1.0)
            img += (1000.0 * prof / norm).astype(np.float32)
            xs.append(sx)
            ys.append(sy)

    xs_a = np.array(xs, dtype=np.float64)
    ys_a = np.array(ys, dtype=np.float64)
    psf, _, _, scatter = tile.nearest_star_psfs(img, ivar, xs_a, ys_a)
    assert scatter < 1e-3  # stars of one shape
    wing = tile.psf_wing_correction(img, ivar, xs_a, ys_a)
    assert 1.01 < wing < 1.10
    # Fitted star flux * wing_corr matches analytic infinite-aperture flux.
    sub = img[
        int(ys_a[0]) - 20 : int(ys_a[0]) + 21,
        int(xs_a[0]) - 20 : int(xs_a[0]) + 21,
    ]
    f_fit = float(np.sum(sub * psf[0]) / np.sum(psf[0] ** 2))
    assert abs((f_fit * wing) / 1000.0 - 1.0) < 0.02


def _add_gaussian_star(img, sx, sy, fwhm, flux=5000.0):
    sig = fwhm / 2.354820045
    h = int(np.ceil(5.0 * sig)) + 2
    y0, y1 = max(0, int(sy) - h), min(img.shape[0], int(sy) + h + 1)
    x0, x1 = max(0, int(sx) - h), min(img.shape[1], int(sx) + h + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    g = np.exp(-0.5 * ((xx - sx) ** 2 + (yy - sy) ** 2) / (sig * sig))
    img[y0:y1, x0:x1] += (flux * g / (2.0 * np.pi * sig * sig)).astype(np.float32)


def test_nearest_star_psfs_stays_on_local_side_of_seeing_edge():
    """Eight sharp stars in a corner are not outvoted by 25 blurry stars across an
    exposure edge, as far away as a coadd's stars lie."""
    size = 4000
    img = np.zeros((size, size), dtype=np.float32)
    ivar = np.ones((size, size), dtype=np.float32)
    corner = [(x, y) for x in (180, 340, 500) for y in (180, 340, 500)][:8]
    rest = [(x, y) for x in np.linspace(1300, 3900, 5) for y in np.linspace(100, 3900, 5)]
    for stars, fwhm in ((corner, 2.5), (rest, 4.5)):
        for sx, sy in stars:
            _add_gaussian_star(img, float(sx), float(sy), fwhm=fwhm)
    psf, _, _, _ = tile.nearest_star_psfs(
        img, ivar, *np.array(corner + rest, dtype=float).T
    )
    assert abs(tile.psf_fwhm_pix(psf[0]) - 2.5) < 0.3
    assert abs(tile.psf_fwhm_pix(psf[-1]) - 4.5) < 0.3


def test_nearest_star_psfs_beats_the_noise_of_its_stars():
    """The PSF of a cell is the mean of all stars around it, the bright ones first:
    where every star is slightly wider or narrower than the PSF, and faint ones are
    noisy, it is nearer to the truth than a few stars' mean can be."""
    rng = np.random.default_rng(3)
    size, n = 3000, 120
    x, y = rng.uniform(60, size - 60, (2, n))
    img = rng.normal(0.0, 1.0, (size, size)).astype(np.float32)
    flux = np.where(np.arange(n) % 4 == 0, 2e4, 1.5e3)
    for sx, sy, f, w in zip(x, y, flux, rng.normal(3.5, 0.07, n)):
        _add_gaussian_star(img, sx, sy, fwhm=w, flux=f)
    psf, _, _, _ = tile.nearest_star_psfs(img, np.ones_like(img), x, y)
    truth = _gaussian_psf(41, 3.5 / 2.3548)
    share = (psf * truth).sum((1, 2)) / (truth**2).sum()
    assert np.std(share) < 0.0085
    assert abs(np.mean(share) - 1.0) < 0.01


def test_nearest_star_psfs_leaves_out_the_stars_own_motion():
    """Stars that moved since r, each its own way, do not widen the PSF; the
    offset that all share stays in it."""
    size = 900
    img = np.zeros((size, size), dtype=np.float32)
    xs, ys = (g.ravel() for g in np.meshgrid(*2 * [np.linspace(60.0, 840.0, 8)]))
    motion = np.random.default_rng(3).normal(0.0, 0.4, (2, len(xs)))
    motion -= np.median(motion, axis=1, keepdims=True)
    for x, y in zip(xs + motion[0] + 0.3, ys + motion[1] - 0.2):
        _add_gaussian_star(img, x, y, fwhm=3.5)
    psf, _, _, _ = tile.nearest_star_psfs(img, np.ones_like(img), xs, ys)
    yy, xx = np.mgrid[-20:21, -20:21]
    x0, y0 = ((psf * g).sum(axis=(1, 2)) for g in (xx, yy))
    var = (psf * (xx**2 + yy**2)).sum(axis=(1, 2)) / 2 - (x0**2 + y0**2) / 2
    # Stars stacked at their r positions are wider by up to 6% in area.
    np.testing.assert_allclose(var, (3.5 / 2.354820045) ** 2, rtol=0.02)
    assert abs(np.median(x0) - 0.3) < 0.1 and abs(np.median(y0) + 0.2) < 0.1


def test_star_stamps_drops_cr_clipped_cores_and_resists_crowding():
    """Sky-weight coadds drop CR-clipped star cores (ivar drop at center) and
    ignore bright neighbor stars in the 32-40 px sky ring, while Poisson-weight
    coadds keep all stars."""
    size = 900
    img = np.zeros((size, size), dtype=np.float32)
    ivar = np.ones((size, size), dtype=np.float32)
    rng = np.random.default_rng(42)

    # 24 unclipped sharp stars (FWHM 3.0 px) with crowded neighbors in their
    # 32-40 px sky annulus (simulating a globular cluster halo like M13).
    xs, ys = [], []
    grid = [(sx, sy) for sx in np.linspace(90, 810, 6) for sy in np.linspace(90, 810, 4)]
    for sx, sy in grid:
        _add_gaussian_star(img, sx, sy, fwhm=3.0, flux=5000.0)
        for ang in np.linspace(0, 2 * np.pi, 10, endpoint=False):
            _add_gaussian_star(
                img, sx + 36.0 * np.cos(ang), sy + 36.0 * np.sin(ang),
                fwhm=3.5, flux=400.0,
            )
        xs.append(sx)
        ys.append(sy)

    # 36 CR-clipped blurry stars (FWHM 4.8 px) whose central weight dropped 50%.
    for sx in np.linspace(135, 765, 6):
        for sy in np.linspace(135, 765, 6):
            _add_gaussian_star(img, sx, sy, fwhm=4.8, flux=5000.0)
            ix, iy = int(round(sx)), int(round(sy))
            ivar[iy - 1 : iy + 2, ix - 1 : ix + 2] = 0.5
            xs.append(sx)
            ys.append(sy)

    xs_a, ys_a = np.array(xs), np.array(ys)
    img += rng.normal(0.0, 0.2, img.shape).astype(np.float32)

    psf, _, _, _ = tile.nearest_star_psfs(img, ivar, xs_a, ys_a)
    assert abs(tile.psf_fwhm_pix(psf[0]) - 3.0) < 0.3
    yy, xx = np.mgrid[-20:21, -20:21]
    rr = np.hypot(xx, yy)
    assert np.median(psf[0][(rr > 15) & (rr <= 20)]) > -2e-5
    ix0, iy0 = int(round(grid[0][0])), int(round(grid[0][1]))
    sub = img[iy0 - 20 : iy0 + 21, ix0 - 20 : ix0 + 21]
    f_fit = float(np.sum(sub * psf[0]) / np.sum(psf[0] ** 2))
    assert abs(f_fit / 5000.0 - 1.0) < 0.03

    _, _, _, _, clipped = tile.star_stamps(
        img, ivar, xs_a, ys_a, return_clipped=True
    )
    assert (~clipped).sum() == len(grid)
    assert clipped.sum() == len(xs) - len(grid)

    # Poisson-variance map with mixed bright and faint stars: bright stars have
    # low core ivar while faint stars have ~flat ivar; none should be flagged.
    img_p = img.copy()
    faint_x, faint_y = [], []
    for sx in np.linspace(120, 780, 4):
        for sy in np.linspace(120, 780, 4):
            _add_gaussian_star(img_p, sx, sy, fwhm=3.0, flux=15.0)
            faint_x.append(sx)
            faint_y.append(sy)
    ivar_poisson = (1.0 / (1.0 + 0.05 * np.maximum(img_p, 0.0))).astype(np.float32)
    _, _, _, _, clipped_p = tile.star_stamps(
        img_p,
        ivar_poisson,
        np.concatenate([xs_a[: len(grid)], faint_x]),
        np.concatenate([ys_a[: len(grid)], faint_y]),
        return_clipped=True,
    )
    assert not clipped_p.any()

    # Empty / NaN star inputs return empty arrays cleanly.
    st_e, _, _, _, cl_e = tile.star_stamps(
        img, ivar, np.array([np.nan, 5.0]), np.array([50.0, 5.0]), return_clipped=True
    )
    assert len(st_e) == 0 and len(cl_e) == 0


def test_shape_weighted_asymmetric_shifted_psf_invariance():
    """Shifted asymmetric PSFs recover exact point-source flux and zero colour bias."""
    stamp_s = 48
    fft_n = jax_backend.fft_size(stamp_s)
    p_size = 25
    c = (p_size - 1) / 2.0
    yy, xx = np.mgrid[0:p_size, 0:p_size]

    # Deliberate sub-pixel astrometric shifts and different widths across bands
    shifts = [(0.55, -0.40, 1.4), (-0.45, 0.50, 2.1), (0.20, 0.60, 1.7)]
    psfs = []
    for dx, dy, sig in shifts:
        p = np.exp(-0.5 * ((xx - c - dx) ** 2 + (yy - c - dy) ** 2) / (sig * sig))
        psfs.append((p / p.sum()).astype(np.float32))
    psfs = np.stack(psfs, axis=0)
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)

    true_flux = np.array([120.0, 250.0, 180.0], dtype=np.float32)
    x0 = np.array([[23.3]], dtype=np.float32)
    y0 = np.array([[24.7]], dtype=np.float32)
    kx, ky = jax_backend.kgrid(fft_n)
    ph = kx * x0[0, 0] + ky * y0[0, 0]
    spec = psf_k[0] * (np.cos(ph) - 1j * np.sin(ph))[None]
    unit = np.fft.irfft2(spec, s=(fft_n, fft_n), axes=(-2, -1))[
        :, :stamp_s, :stamp_s
    ]
    data = (unit * true_flux[:, None, None])[None].astype(np.float32)
    ivar = np.full_like(data, 100.0)

    th0 = np.array([[[0.0, 0.0, np.log(0.4), 1.0, 0.0, 0.0]]], dtype=np.float32)
    res = jax_backend.fit_scenes(
        data,
        ivar,
        psfs[None],
        x0,
        y0,
        th0,
        np.array([[True]]),
        np.array([[True]]),
        free=np.array([[False]]),
        n_iter=1,
        sig_floor=2.8,
    )
    np.testing.assert_allclose(res["sw_flux"][0], true_flux, rtol=5e-3)

    gf, _ = jax_backend.gaap_photometry(
        data,
        ivar,
        psf_k,
        np.array([0], dtype=np.int32),
        x0[:, 0],
        y0[:, 0],
        np.array([3.2], dtype=np.float32),
    )
    np.testing.assert_allclose(gf[0], true_flux, rtol=5e-3)


def test_shape_weighted_colour_gradient_deblending_and_variance():
    """Deblended elliptical shape-weighted photometry removes neighbour pull,
    tracks the inner colour gradient, and has calibrated MC variance."""
    stamp_s = 64
    fft_n = jax_backend.fft_size(stamp_s)
    p_size = 25
    c = (p_size - 1) / 2.0
    yy, xx = np.mgrid[0:p_size, 0:p_size]
    psfs = np.stack(
        [
            np.exp(-0.5 * ((xx - c) ** 2 + (yy - c) ** 2) / (sig * sig))
            for sig in (1.5, 2.2)
        ],
        axis=0,
    ).astype(np.float32)
    psfs /= psfs.sum(axis=(-2, -1), keepdims=True)
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)

    # Target at (32, 32): compact red bulge (re=1.6, flux=[100, 300]) +
    # extended blue disc (re=6.5, g1=0.35, flux=[250, 150]), plus a bright blue
    # neighbour at (38.5, 32) (flux=[600, 120]).
    th_bulge = np.array([0.0, 0.0, np.log(1.6), 1.0, 0.0, 0.0], dtype=np.float32)
    th_disc = np.array([0.0, 0.0, np.log(6.5), 1.0, 0.35, 0.0], dtype=np.float32)
    th_nbr = np.array([0.0, 0.0, np.log(2.0), 1.0, 0.0, 0.0], dtype=np.float32)
    f_bulge = np.array([100.0, 300.0], dtype=np.float32)
    f_disc = np.array([250.0, 150.0], dtype=np.float32)
    f_nbr = np.array([600.0, 120.0], dtype=np.float32)

    img_clean = _render_scene(
        [th_bulge, th_disc, th_nbr],
        [f_bulge, f_disc, f_nbr],
        [32.0, 32.0, 38.5],
        [32.0, 32.0, 32.0],
        psf_k[0],
        stamp_s,
    )
    ivar = np.full((1, 2, stamp_s, stamp_s), 25.0, dtype=np.float32)

    th0 = np.array(
        [
            [
                [0.0, 0.0, np.log(3.2), 1.0, 0.2, 0.0],
                [0.0, 0.0, np.log(2.0), 1.0, 0.0, 0.0],
            ]
        ],
        dtype=np.float32,
    )
    x0 = np.array([[32.0, 38.5]], dtype=np.float32)
    y0 = np.array([[32.0, 32.0]], dtype=np.float32)
    act = np.array([[True, True]])
    pt = np.array([[False, False]])

    res = jax_backend.fit_scenes(
        img_clean[None],
        ivar,
        psfs[None],
        x0,
        y0,
        th0,
        pt,
        act,
        n_iter=12,
        sig_floor=2.6,
    )
    gf, _ = jax_backend.gaap_photometry(
        img_clean[None],
        ivar,
        psf_k,
        np.array([0], dtype=np.int32),
        x0[:, 0],
        y0[:, 0],
        np.array([3.8], dtype=np.float32),
    )

    col_tot_true = -2.5 * np.log10(
        (f_bulge[0] + f_disc[0]) / (f_bulge[1] + f_disc[1])
    )
    col_sw = float(-2.5 * np.log10(res["sw_flux"][0, 0] / res["sw_flux"][0, 1]))
    col_gaap = float(-2.5 * np.log10(gf[0, 0] / gf[0, 1]))
    # Un-deblended GAaP is pulled blue by the bright blue neighbour, while
    # deblended shape-weighted photometry removes the neighbour and up-weights
    # the compact red bulge relative to total-flux colour.
    assert col_gaap < col_tot_true - 0.15
    assert col_sw > col_tot_true + 0.35

    # Monte Carlo variance calibration at fixed converged shape
    rng = np.random.default_rng(42)
    n_mc = 48
    noise = rng.normal(0.0, 0.2, size=(n_mc, 2, stamp_s, stamp_s)).astype(
        np.float32
    )
    noisy = img_clean[None] + noise
    mc_res = jax_backend.fit_scenes(
        noisy,
        np.repeat(ivar, n_mc, axis=0),
        np.repeat(psfs[None], n_mc, axis=0),
        np.repeat(x0, n_mc, axis=0),
        np.repeat(y0, n_mc, axis=0),
        np.repeat(res["theta"], n_mc, axis=0),
        np.repeat(pt, n_mc, axis=0),
        np.repeat(act, n_mc, axis=0),
        free=np.zeros((n_mc, 2), dtype=bool),
        n_iter=0,
        sig_floor=2.6,
    )
    pulls = (mc_res["sw_flux"] - res["sw_flux"]) / np.sqrt(mc_res["sw_var"])
    pull_std = np.std(pulls, axis=0)
    assert np.all((pull_std > 0.70) & (pull_std < 1.35))

    # Single-band (r-only) tile runs cleanly through fit_tile_arrays
    r_img = img_clean[:1]
    r_ivar = ivar[0, :1]
    raw_r, _ = fit_tile_arrays(
        r_img,
        r_ivar,
        psfs[:1],
        np.zeros((2, 1), dtype=np.int32),
        np.array([32.0, 38.5]),
        np.array([32.0, 32.0]),
        np.array([21.0, 20.0]),
        np.array([3.2, 2.0]),
        fr_star=1.8,
        noise_corr=np.ones(1, dtype=np.float32),
        targets=np.array([0]),
        backend="cpu",
    )
    assert raw_r["ok"][0, 0]
    assert np.isfinite(raw_r["sw"][0, 0]) and np.isfinite(raw_r["sw_err"][0, 0])


def test_tractor_runner_fused_frostz_respects_flux_mode(tmp_path, monkeypatch):
    """tile_photometry_runner invokes fused frostz once and preserves FROSTZ_FLUX_MODE."""
    import logging

    import shapepipe.modules.tile_photometry_runner as ph_mod

    _starless_tile(tmp_path, 3)
    inputs = _tile_photometry_inputs(tmp_path)
    seen = {}

    class _FakeTractor:
        def __init__(self, **kwargs):
            seen["init"] = kwargs

        def process(self):
            seen["process_calls"] = seen.get("process_calls", 0) + 1
            return {"n_psf_stars_sel": 30}

    monkeypatch.setattr(ph_mod, "TractorPhotometry", _FakeTractor)
    monkeypatch.delenv("SP_JAX_SERVER", raising=False)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    ph_mod.tile_photometry_runner(
        inputs,
        {"output": str(out_dir)},
        "-123-456",
        _runner_config(
            PREPARED_DIR=str(tmp_path / "prepared"),
            BAND_DIRS=str(tmp_path),
            BANDS="r",
            SKY="False",
            FROSTZ_BUNDLE_PATH=str(tmp_path / "bundle.npz"),
            FROSTZ_FLUX_MODE="tractor",
            FROSTZ_MIN_BANDS="3",
        ),
        "TILE_PHOTOMETRY_RUNNER",
        logging.getLogger("test"),
    )
    assert seen["process_calls"] == 1
    assert seen["init"]["sky"] is False
    assert seen["init"]["frostz_flux_mode"] == "tractor"
    assert seen["init"]["frostz_min_bands"] == 3


def test_the_sersic_table_matches_galsim():
    """The untruncated profiles agree with GalSim between the table's rows as
    well as on them, and at the smallest index the slope is the one of the
    transform itself, which the table's edge does not reach."""
    galsim = pytest.importorskip("galsim")
    k = np.logspace(-2, 1.5, 40)
    kx, ky = jnp.asarray(k, jnp.float32), jnp.zeros(len(k), jnp.float32)
    table = jnp.asarray(hankel.hankel_table(trunc=None)["spline"], jnp.float32)

    def drawn(n, tbl=table):
        return jax_backend._sersic_amp_and_grad(
            kx, ky, jnp.float32(0.0), jnp.float32(n), 0.0, 0.0, False, tbl)

    params = galsim.GSParams(kvalue_accuracy=1e-6)
    for n in (0.5, 0.51, 0.5375, 0.6, 0.7125, 1.0, 1.7625, 4.0, 5.9):
        profile = galsim.Sersic(n=n, half_light_radius=1.0, gsparams=params)
        expected = [profile.kValue(ki, 0.0).real for ki in k]
        np.testing.assert_allclose(drawn(n)[0], expected, atol=3e-4)
    step = (drawn(0.51)[0] - drawn(0.5)[0]) / 0.01
    slope = (drawn(0.5)[2] + drawn(0.51)[2]) / 2
    np.testing.assert_allclose(slope, step, atol=1e-3)

    trunc_tbl = jnp.asarray(hankel.hankel_table()["spline"], jnp.float32)
    step_t = (drawn(0.51, trunc_tbl)[0] - drawn(0.5, trunc_tbl)[0]) / 0.01
    slope_t = (drawn(0.5, trunc_tbl)[2] + drawn(0.51, trunc_tbl)[2]) / 2
    np.testing.assert_allclose(slope_t, step_t, atol=1e-3)

    q = 10.0 ** hankel.hankel_table(trunc=None)["logq_grid"]
    at_half = jax_backend._sersic_amp_and_grad(
        jnp.asarray(q), jnp.zeros(len(q)), 0.0, 0.5, 0.0, 0.0, False,
        jnp.asarray(hankel.hankel_table(trunc=None)["spline"]))[2]
    near = [np.array([galsim.Sersic(n=n, half_light_radius=1.0, gsparams=params)
                      .kValue(ki, 0.0).real for ki in k]) for n in (0.5, 0.504)]
    np.testing.assert_allclose(
        np.interp(np.log10(k), np.log10(q), at_half),
        (near[1] - near[0]) / 0.004, atol=6e-3)


def test_the_sersic_slopes_have_no_jump_at_a_knot():
    """A slope that jumps there gives chi2 a kink, on which a fit stops."""
    k = np.logspace(-1.5, 1, 200)
    table = jnp.asarray(hankel.hankel_table()["spline"])

    def slopes(log_re, n):
        return np.stack(jax_backend._sersic_amp_and_grad(
            jnp.asarray(k), jnp.zeros(len(k)), log_re, n, 0.2, 0.1, False, table
        )[1:])

    for at, step in ((1.5, 1e-7), (1.5125, 1e-7)):  # a knot, and between two
        np.testing.assert_allclose(
            slopes(0.0, at - step), slopes(0.0, at + step), atol=1e-5
        )
    np.testing.assert_allclose(slopes(-1e-7, 1.5), slopes(1e-7, 1.5), atol=1e-5)


def test_fits_agree_with_the_original_tractor():
    """Real blends and single galaxies of a simulated tile (r = 22.5 to 25), as
    Dustin Lang's Tractor fits them to the same pixels with the same priors.

    ``scripts/python/tractor_reference.py`` wrote its answers. Both implementations
    taper the Sersic profile at several half-light radii (with slightly different
    radii at large n), which shifts total-flux uncertainties slightly while
    cancelling in the colours.
    """
    path = Path(__file__).parents[1] / "fixtures" / "tractor_reference.npz"
    ref = dict(np.load(path))
    n = len(ref["data"])
    fit = jax_backend.fit_scenes(
        ref["data"], ref["ivar"],
        np.tile(ref["psf"], (n, 1, 1, 1)), ref["x0"], ref["y0"], ref["theta0"],
        np.zeros_like(ref["active"]), ref["active"])
    assert fit["converged"].all()
    error = np.sqrt(ref["flux_var"])

    def log_colours(flux):
        return np.log(np.abs(flux / flux[:, 2:3]))

    relative = np.hypot(error / ref["flux"], (error / ref["flux"])[:, 2:3])
    difference = np.abs(log_colours(fit["flux"]) - log_colours(ref["flux"]))
    assert np.all(difference < 0.1 * np.abs(relative))
    r_ratio = fit["flux"][:, 2] / ref["flux"][:, 2]
    assert np.all((r_ratio > 0.97) & (r_ratio < 1.1))
    e_ratio = np.sqrt(fit["flux_var_tot"]) / error
    assert np.all((e_ratio > 0.80) & (e_ratio < 1.5))
    assert np.median(e_ratio) < 1.1


def test_a_bright_source_outside_the_stamp_joins_the_fit():
    """A faint target's stamp holds the light of a bright source beyond its edge."""
    from shapepipe.modules.tractor_package import scenes

    x, y = np.array([100.0, 125.0, 75.0]), np.array([100.0, 100.0, 100.0])
    mag, size = np.array([24.5, 20.0, 24.5]), np.array([2.2, 2.2, 2.2])
    (bucket,) = scenes.plan_scenes(
        x, y, mag, np.full(3, 32), targets=np.array([0]), re_pix=size
    )
    assert set(bucket.nbr[0][bucket.active[0]]) == {0, 1}


def test_binned_extended_galaxy_recovers_flux_and_size():
    """A bright extended galaxy is fitted on a 2x2 binned stamp while a bright
    compact star stays at native resolution; binned flux, size, and colour are
    unbiased."""
    n_bands, size = 2, 256
    psfs = np.stack([_gaussian_psf(21, 1.8), _gaussian_psf(21, 2.4)], axis=0)
    bf = scenes.bin_factor(
        np.array([18.5, 18.5, 22.0]),
        np.array([11.0, 2.0, 3.0]),
        fr_star=1.9,
    )
    np.testing.assert_array_equal(bf, [2, 1, 1])

    # Render a bright n=2 extended galaxy (re=12 native px) directly at native
    # resolution on a 192x192 patch, then fit via fit_tile_arrays (which bins 2x2).
    fft_nat = jax_backend.fft_size(192)
    pk_nat = jax_backend.precompute_psf_k(psfs, fft_nat)
    th_true = np.array(
        [[0.0, 0.0, np.log(12.0), 2.0, 0.2, -0.1]], dtype=np.float32
    )
    fl_true = np.array([[50000.0, 80000.0]], dtype=np.float32)
    stamp = _render_scene(th_true, fl_true, [96.0], [96.0], pk_nat, 192)
    img = np.zeros((n_bands, size, size), dtype=np.float32)
    img[:, 32:224, 32:224] = stamp
    ivar = np.ones_like(img)

    raw, _ = fit_tile_arrays(
        img,
        ivar,
        psfs,
        np.arange(n_bands)[None],
        np.array([128.0]),
        np.array([128.0]),
        np.array([18.2]),
        np.array([12.0]),
        fr_star=1.9,
        noise_corr=np.ones(n_bands, dtype=np.float32),
        backend="cpu",
    )
    np.testing.assert_allclose(raw["flux"][0], fl_true[0], rtol=0.02)
    assert raw["re_arcsec"][0] == pytest.approx(12.0 * PIX_SCALE, rel=0.05)
    assert raw["sersic_n"][0] == pytest.approx(2.0, abs=0.15)
    col_true = -2.5 * np.log10(fl_true[0, 0] / fl_true[0, 1])
    col_sw = -2.5 * np.log10(raw["sw"][0, 0] / raw["sw"][0, 1])
    assert abs(col_sw - col_true) < 0.02


def test_model_error_is_sky_invariant_and_preserves_aperture_errors():
    """Model-error weighting ignores flat sky pedestals and leaves GAaP and
    shape-weighted pixel-noise errors at the raw inverse variance."""
    rng = np.random.default_rng(13)
    stamp_s = 32
    psfs = np.stack([_gaussian_psf(21, 1.8), _gaussian_psf(21, 2.2)], axis=0)
    psf_k = jax_backend.precompute_psf_k(psfs[None], jax_backend.fft_size(stamp_s))
    th = np.array([[0.0, 0.0, np.log(2.5), 1.5, 0.0, 0.0]], dtype=np.float32)
    fl = np.array([[4000.0, 6000.0]], dtype=np.float32)
    img = _render_scene(th, fl, [16.0], [16.0], psf_k[0], stamp_s)
    data = (img + rng.normal(0.0, 1.0, img.shape).astype(np.float32))[None]
    ivar = np.ones_like(data)

    iv_a = np.asarray(jax_backend._apply_model_error(data, ivar, 0.08))
    iv_b = np.asarray(jax_backend._apply_model_error(data + 50.0, ivar, 0.08))
    np.testing.assert_allclose(iv_a, iv_b, rtol=1e-5, atol=1e-6)
    assert iv_a[0, 0, 16, 16] < 0.2 * ivar[0, 0, 16, 16]

    # Masked unzeroed bright trails and half-OOB zero-filled edges do not
    # contaminate neighbouring valid pixels or break pedestal invariance.
    data_edge = np.full((1, 1, stamp_s, stamp_s), 50.0, dtype=np.float32)
    ivar_edge = np.ones_like(data_edge)
    data_edge[:, :, :, :20] = 0.0
    ivar_edge[:, :, :, :20] = 0.0
    data_edge[:, :, 4:8, 22:26] = 1e4
    ivar_edge[:, :, 4:8, 22:26] = 0.0
    iv_edge = np.asarray(
        jax_backend._apply_model_error(data_edge, ivar_edge, 0.08)
    )
    np.testing.assert_allclose(
        iv_edge[ivar_edge > 0.0], 1.0, rtol=1e-5, atol=1e-6
    )
    assert np.all(iv_edge[ivar_edge == 0.0] == 0.0)

    common = dict(
        data=data,
        ivar=ivar,
        psf=psfs[None],
        x0=np.array([[16.0]], dtype=np.float32),
        y0=np.array([[16.0]], dtype=np.float32),
        theta0=th[None],
        point=np.zeros((1, 1), dtype=bool),
        active=np.ones((1, 1), dtype=bool),
        n_iter=0,
        sig_w=np.array([4.0], dtype=np.float32),
    )
    r0 = jax_backend.fit_scenes(**common, model_err=0.0)
    r8 = jax_backend.fit_scenes(**common, model_err=0.08)
    np.testing.assert_allclose(r8["gaap_err"], r0["gaap_err"], rtol=1e-5)
    np.testing.assert_allclose(r8["sw_var"], r0["sw_var"], rtol=1e-5)


def test_a_star_keeps_its_flux_when_the_psf_is_a_little_wide():
    """Bright stars under a PSF 3% wider than they are: their total flux is
    right to 4% on both sides of a jump in seeing, where the error that lets a
    galaxy's outskirts count would hand it to the wings and lose 7%."""
    size, sigma, flux = 640, np.array([1.6, 2.4]), 4e4
    yy, xx = np.mgrid[:size, :size]
    grid = np.arange(40.0, size, 80.0)
    x, y = (g.ravel() for g in np.meshgrid(grid, grid))
    side = (x > size / 2).astype(int)
    img = np.zeros((1, size, size), dtype=np.float32)
    for x0, y0, s in zip(x, y, sigma[side]):
        r2 = (xx - x0) ** 2 + (yy - y0) ** 2
        img[0] += flux * np.exp(-0.5 * r2 / s**2) / (2 * np.pi * s**2)
    psf = np.stack([_gaussian_psf(41, 1.03 * s) for s in sigma])
    raw, _ = fit_tile_arrays(
        img,
        np.ones_like(img),
        psf,
        side[:, None],
        x,
        y,
        np.full(len(x), 19.0),
        1.1774 * sigma[side],
        fr_star=1.1774 * sigma[0],
        noise_corr=np.ones(1, dtype=np.float32),
        backend="cpu",
    )
    # Beside the jump the stars around a star are mostly those across it.
    away = abs(x - size / 2) > 60.0
    np.testing.assert_allclose(raw["flux"][away, 0], flux, rtol=0.04)


def test_shredded_faint_knots_keep_fixed_shapes():
    """Faint knots inside a brighter galaxy's disk keep fixed shapes while
    comparable neighbours remain free."""
    x = np.array([100.0, 106.0, 108.0, 125.0])
    y = np.array([100.0, 100.0, 102.0, 100.0])
    rmag = np.array([18.0, 21.0, 18.8, 22.0])
    re = np.array([8.0, 2.0, 3.0, 2.0])
    (bk,) = scenes.plan_scenes(
        x, y, rmag, scenes.stamp_size(rmag, re),
        targets=np.array([0]), re_pix=re,
        bin_factors=scenes.bin_factor(rmag, re, fr_star=1.9),
    )
    free_map = {int(n): bool(f) for n, f in zip(bk.nbr[0], bk.free[0]) if n >= 0}
    assert free_map[0] is True
    assert free_map[1] is False  # faint knot within 2.5 * re
    assert free_map[2] is True   # comparable bright companion stays free
    assert free_map[3] is True   # faint neighbour outside 2.5 * re stays free


def test_partial_band_without_clean_psf_stars_counts_as_absent(
    tmp_path: Path, monkeypatch
):
    """A partial coadd band with zero clean PSF stars is dropped so the
    remaining bands (z2 included) and photo-z fit as if it were not there."""
    pytest.importorskip("pyarrow")
    monkeypatch.setenv("SP_THREADS", "1")
    rng = np.random.default_rng(77)
    tile_dir = tmp_path / "tiles"
    tile_dir.mkdir()

    size = 256
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array(
        [[-PIX_SCALE / 3600.0, 0.0], [0.0, PIX_SCALE / 3600.0]]
    )
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()

    n_star, n_gal = 16, 4
    n_tot = n_star + n_gal
    xs = rng.uniform(45.0, size - 45.0, size=n_tot)
    ys = rng.uniform(45.0, size - 45.0, size=n_tot)
    ra, dec = wcs.all_pix2world(xs, ys, 0)
    is_star = np.arange(n_tot) < n_star
    mag_auto = np.where(is_star, rng.uniform(18.5, 20.2, size=n_tot), 21.0)
    flux_rad = np.where(is_star, 2.0, 3.2)

    for b, fname, sig in (
        ("r", "CFIS.123.456.r.fits", 1.8),
        ("z2", "PSS.DR4gold.123.456.z.fits", 2.3),
    ):
        img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
        psf = _gaussian_psf(21, sig)
        for idx in range(n_tot):
            amp = 10.0 ** (-0.4 * (mag_auto[idx] - BAND_ZP[b]))
            ix, iy = int(round(xs[idx])), int(round(ys[idx]))
            stamp = (
                psf * amp
                if is_star[idx]
                else _gaussian_psf(21, sig * 1.3) * amp
            )
            img[iy - 10 : iy + 11, ix - 10 : ix + 11] += stamp
        fits.PrimaryHDU(data=img, header=hdr).writeto(tile_dir / fname)
        fits.PrimaryHDU(data=np.ones_like(img), header=hdr).writeto(
            tile_dir / fname.replace(".fits", ".weight.fits")
        )

    # Subaru z covers only a 10-pixel border strip: zero clean stars fit inside.
    z_img = np.zeros((size, size), dtype=np.float32)
    z_img[:, :10] = rng.normal(0.0, 1.0, size=(size, 10)).astype(np.float32)
    z_mask = np.zeros((size, size), dtype=np.int32)
    z_mask[:, 10:] = 1
    z_var = np.full((size, size), np.nan, dtype=np.float32)
    z_var[:, :10] = 1.0
    mhdr = hdr.copy()
    mhdr["MP_NO_DATA"] = 0
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(data=z_img, header=hdr),
            fits.ImageHDU(data=z_mask, header=mhdr),
            fits.ImageHDU(data=z_var, header=hdr),
        ]
    ).writeto(tile_dir / "WISHES.123.456.z.fits")

    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        NUMBER=np.arange(1, n_tot + 1, dtype=np.int64),
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=mag_auto,
        FLUX_RADIUS=flux_rad,
        FLAGS=np.zeros(n_tot, dtype=np.int32),
        STAR_FLAG=is_star,
    )

    # Minimal frostz bundle to verify photo-z uses r and z2 when z is absent.
    from shapepipe.modules.frostz_package.frostz import BANDS as FZ_BANDS

    z_grid = np.linspace(0.05, 1.5, 30).astype(np.float32)
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1.0, 2.0, 6)
    f_grid = (lam / 0.64) ** slope[:, None] * (1.0 + 0.1 * z_grid[:, None, None])
    prior = dict(
        lnw=np.zeros(6),
        pc=np.zeros(2),
        pd=np.zeros(2),
        pal=np.full(2, np.log(2.0)),
        pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1),
        pdb=np.zeros(2),
    )
    bundle = tmp_path / "bundle.npz"
    np.savez(
        bundle,
        bands=np.array(FZ_BANDS),
        prior_mix=0.5,
        z_grid=z_grid,
        group=np.arange(6) * 2 // 6,
        flux=f_grid.astype(np.float32),
        b_ln=np.zeros((len(z_grid), 6), dtype=np.float32),
        v_dcr=np.full((len(z_grid), 6), 0.005, dtype=np.float32),
        err_scale=np.ones(6),
        err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )

    out_with_z = tmp_path / "with_z.parquet"
    fz_with_z = tmp_path / "fz_with_z.parquet"
    meta_with_z = TractorPhotometry(
        det_path, "123.456", [tile_dir], out_with_z,
        bands=("r", "z", "z2"), backend="cpu", prepared_dir=tmp_path,
        frostz_bundle_path=bundle, frostz_output_path=fz_with_z,
    ).process()
    prepared = pickle.loads((tmp_path / "bands.pkl").read_bytes())
    assert list(prepared["psf"]) == list(prepared["wings"]) == ["z2"]
    assert np.load(tmp_path / "z2_image.npy").shape == (size, size)

    out_no_z = tmp_path / "no_z.parquet"
    fz_no_z = tmp_path / "fz_no_z.parquet"
    TractorPhotometry(
        det_path, "123.456", [tile_dir], out_no_z,
        bands=("r", "z2"), backend="cpu",
        frostz_bundle_path=bundle, frostz_output_path=fz_no_z,
    ).process()

    assert meta_with_z["bands_present"] == ["r", "z2"]
    assert meta_with_z["band_info"]["z"]["psf_source"] == "none"

    cols_with, _ = calibration.read_tractor_parquet(out_with_z)
    cols_no, _ = calibration.read_tractor_parquet(out_no_z)
    assert not cols_with["OK_z"].any()
    assert np.all(np.isnan(cols_with["FLUX_z"]))
    assert np.all(np.isnan(cols_with["FLUX_SW_z"]))
    assert cols_with["OK_r"].all() and cols_with["OK_z2"].all()
    for col in ("FLUX_r", "FLUX_z2", "FLUX_SW_r", "FLUX_SW_z2", "TRACTOR_RE"):
        np.testing.assert_allclose(cols_with[col], cols_no[col], rtol=1e-6)

    import pyarrow.parquet as pq

    sed_with = pq.read_table(fz_with_z)
    sed_no = pq.read_table(fz_no_z)
    assert np.all(sed_with["NBAND"].to_numpy() == 2)
    assert np.all(np.isfinite(sed_with["Z_PHOT"].to_numpy()))
    np.testing.assert_allclose(
        sed_with["Z_PHOT"].to_numpy(), sed_no["Z_PHOT"].to_numpy(), rtol=1e-6
    )


def test_local_star_size_in_fit_tile_arrays_ignores_flagged_detections():
    """Bright flagged detections with small radii do not pull local_star_size
    down and apply the model-error floor to clean stars."""
    size, sigma, flux = 512, 2.0, 4e4
    yy, xx = np.mgrid[:size, :size]
    grid = np.arange(48.0, size, 96.0)
    gx, gy = (g.ravel() for g in np.meshgrid(grid, grid))
    n_clean = len(gx)
    img = np.zeros((1, size, size), dtype=np.float32)
    for x0, y0 in zip(gx, gy):
        r2 = (xx - x0) ** 2 + (yy - y0) ** 2
        img[0] += flux * np.exp(-0.5 * r2 / sigma**2) / (2 * np.pi * sigma**2)

    # Cluster 25 flagged bright detections with smaller FLUX_RADIUS around star 0,
    # outside its stamp so they affect only local_star_size.
    angles = np.linspace(0.0, 2.0 * np.pi, 25, endpoint=False)
    fx = np.clip(gx[0] + 35.0 * np.cos(angles), 6.0, size - 6.0)
    fy = np.clip(gy[0] + 35.0 * np.sin(angles), 6.0, size - 6.0)

    x = np.concatenate([gx, fx])
    y = np.concatenate([gy, fy])
    rmag = np.full(len(x), 19.0)
    fr_star = 1.1774 * sigma
    fr = np.concatenate([np.full(n_clean, fr_star), np.full(len(fx), 0.7 * fr_star)])
    flags = np.concatenate([np.zeros(n_clean, dtype=np.int32), np.full(len(fx), 16, dtype=np.int32)])
    psf = _gaussian_psf(41, 1.03 * sigma)[None]

    raw, _ = fit_tile_arrays(
        img,
        np.ones_like(img),
        psf,
        np.zeros((len(x), 1), dtype=np.int32),
        x,
        y,
        rmag,
        fr,
        fr_star=fr_star,
        noise_corr=np.ones(1, dtype=np.float32),
        targets=np.array([0], dtype=np.int64),
        backend="cpu",
        flags=flags,
    )
    # Without flags == 0, local_star_size drops to 0.7 * fr_star so star 0 gets
    # model_err = 0.08 and its total flux drops ~7% below true under the 3%-wide PSF.
    assert abs(raw["flux"][0, 0] / flux - 1.0) < 0.04


def test_load_band_image_excludes_zero_ivar_hsc_nodata(tmp_path):
    """Partial HSC coadds whose MP_NO_DATA pixels carry non-zero interpolated
    values do not corrupt calibrate_band noise_corr or ivar_scale."""
    from astropy.io import fits

    rng = np.random.default_rng(123)
    ny, nx = 500, 500
    img = rng.normal(0.0, 1.0, (ny, nx)).astype(np.float32)
    mask = np.zeros((ny, nx), dtype=np.int32)
    var = np.ones((ny, nx), dtype=np.float32)
    # 70% uncovered with correlated non-zero interpolated values (as in WISHES/WHIGS).
    uncov = np.zeros((ny, nx), dtype=bool)
    uncov[:, 150:] = True
    mask[uncov] = 1 << 8
    blob = np.repeat(np.repeat(rng.normal(0.0, 2.0, (ny // 10, nx // 10)), 10, 0), 10, 1)
    img[uncov] = (blob[uncov] + 0.5).astype(np.float32)

    hdr_m = fits.Header()
    hdr_m["MP_NO_DATA"] = 8
    hdul = fits.HDUList([
        fits.PrimaryHDU(),
        fits.ImageHDU(img, name="IMAGE"),
        fits.ImageHDU(mask, header=hdr_m, name="MASK"),
        fits.ImageHDU(var, name="VARIANCE"),
    ])
    hdul.writeto(tmp_path / "WISHES.257.286.z.fits")

    loaded_img, loaded_iv, _, good = tile.load_band_image("257.286", "z", [tmp_path])
    assert not np.any(good[uncov])
    assert np.all(loaded_img[uncov] == 0.0)
    _, _, info = tile.calibrate_band(loaded_img, loaded_iv, good, cell=50, inplace=False)
    assert 0.85 < info["noise_corr"] < 1.15
    assert 0.75 < info["ivar_scale"] < 1.25


def test_apply_lone_light_mask_zeroes_img_and_gaap_ignores_zero_ivar_pixels():
    """apply_lone_light_mask zeroes masked image pixels when passed, and
    _gaap_one does not sum raw counts from ivar == 0 pixels."""
    rng = np.random.default_rng(31)
    g = rng.normal(0.0, 1.0, (1000, 1000)).astype(np.float32)
    r = rng.normal(0.0, 1.0, (1000, 1000)).astype(np.float32)
    g[610:630, 120:890] += 5.0
    ivar = np.ones_like(g)
    masks = tile.lone_light_masks({"r": (r, np.ones_like(r)), "g": (g, ivar)})
    tile.apply_lone_light_mask(masks["g"], ivar, img=g)
    assert (ivar[610:630, 130:880] == 0.0).mean() > 0.99
    assert np.all(g[ivar == 0.0] == 0.0)

    # A bright spike on ivar == 0 pixels beside a galaxy must not alter FLUX_GAAP.
    height, width = 96, 96
    psfs = np.stack([_gaussian_psf(21, 1.8)])
    psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(32))
    theta = np.array([[0.0, 0.0, np.log(2.0), 1.2, 0.05, -0.05]], dtype=np.float32)
    stamp = _render_scene(theta, np.array([[500.0]], dtype=np.float32), [16.0], [16.0], psf_k, 32)
    clean = np.zeros((1, height, width), dtype=np.float32)
    clean[:, 32:64, 32:64] = stamp
    iv = np.ones_like(clean)
    iv[:, 46:50, 50:54] = 0.0
    spiked = clean.copy()
    spiked[:, 46:50, 50:54] = 10000.0

    def run(arr):
        return fit_tile_arrays(
            arr, iv, psfs, np.zeros((1, 1), dtype=np.int64),
            np.array([48.0]), np.array([48.0]), np.array([21.0]), np.array([2.5]),
            fr_star=1.8, noise_corr=np.ones(1, dtype=np.float32), backend="cpu",
        )[0]["gaap"][0, 0]

    assert run(spiked) == pytest.approx(run(clean), rel=1e-4)


def test_nonpositive_flux_covariance_marks_variance_nan():
    """_finish marks non-positive flux covariance diagonals NaN (so OK_b becomes
    False) rather than clamping var_fixed to 1e-30 and reporting S/N ~ 1e23."""
    import jax.numpy as jnp

    stamp_s = 16
    fft_n = jax_backend.fft_size(stamp_s)
    psfs = _gaussian_psf(15, 1.8)[None]
    psf_k = jax_backend.precompute_psf_k(psfs, fft_n)
    tables = (
        *jax_backend.kgrid(fft_n),
        jnp.asarray(jax_backend.hankel_table()["spline"], dtype=jnp.float32),
    )
    theta0 = jnp.zeros((1, 6), dtype=jnp.float32)
    scene = jax_backend.Scene(
        psf_k=psf_k,
        x0=jnp.array([8.0], dtype=jnp.float32),
        y0=jnp.array([8.0], dtype=jnp.float32),
        theta0=theta0,
        point=jnp.array([False]),
        active=jnp.array([True]),
        free=jnp.array([True]),
        data=jnp.zeros((1, stamp_s, stamp_s), dtype=jnp.float32),
        ivar=jnp.ones((1, stamp_s, stamp_s), dtype=jnp.float32),
        sig_w=jnp.float32(3.0),
    )
    bad_gram = jnp.array([[[1.0, 2.0], [2.0, 1.0]]], dtype=jnp.float32)
    state = jax_backend._start_state(theta0, 1, stamp_s)._replace(gram=bad_gram)
    res = jax_backend._finish(
        state, scene, psf_k, tables, jnp.bool_(False), jnp.float32(3.0)
    )
    assert np.isnan(float(res["flux_ivar"][0]))
    assert np.isnan(float(res["flux_var_tot"][0]))


def test_all_bands_without_clean_psf_stars_zeroes_metadata(tmp_path: Path, monkeypatch):
    """When every band raises NoCleanStars despite catalogue stars existing,
    metadata records n_psf_stars_sel=0 and bands_present=[] instead of claiming
    measured bands with zero fitted objects."""
    pytest.importorskip("pyarrow")
    monkeypatch.setenv("SP_THREADS", "1")
    rng = np.random.default_rng(19)
    tile_dir = tmp_path / "tiles"
    tile_dir.mkdir()
    size = 256
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIX_SCALE / 3600.0, 0.0], [0.0, PIX_SCALE / 3600.0]])
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    hdr = wcs.to_header()

    # Stars sit inside masked zero-weight region -> stars.sum() > 0, but NoCleanStars in r.
    xs = np.linspace(50.0, 200.0, 10)
    ys = np.full(10, 128.0)
    ra, dec = wcs.all_pix2world(xs, ys, 0)
    img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
    wt = np.ones_like(img)
    wt[100:156, :] = 0.0
    fits.PrimaryHDU(data=img, header=hdr).writeto(tile_dir / "CFIS.123.456.r.fits")
    fits.PrimaryHDU(data=wt, header=hdr).writeto(tile_dir / "CFIS.123.456.r.weight.fits")

    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        NUMBER=np.arange(1, 11, dtype=np.int64),
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=np.full(10, 19.5),
        FLUX_RADIUS=np.full(10, 2.0),
        FLAGS=np.zeros(10, dtype=np.int32),
        STAR_FLAG=np.ones(10, dtype=bool),
    )
    out = tmp_path / "tractor.parquet"
    meta = TractorPhotometry(
        det_path, "123.456", [tile_dir], out, bands=("r",), backend="cpu"
    ).process()
    assert meta["n_fit"] == 0
    assert meta["n_psf_stars_sel"] == 0
    assert meta["bands_present"] == []


def test_a_saturated_star_is_measured_by_its_wings():
    """A point source keeps its flux when the coadd has cut off its core."""
    yy, xx = np.mgrid[:201, :201].astype(float)
    r2 = (xx - 100.3) ** 2 + (yy - 99.8) ** 2
    moffat = (1 + r2 / 3.0**2) ** -3.0
    img = np.minimum(2e5 * moffat / moffat.sum(), 9000.0).astype(np.float32)[None]
    ivar = np.full_like(img, 1 / 25.0)
    stamp = (1 + (np.hypot(*np.mgrid[-20:21, -20:21]) / 3.0) ** 2) ** -3.0
    x, y = np.array([100.3]), np.array([99.8])
    good = np.ones(img[0].shape, dtype=bool)
    lost = tile.mask_saturated(img[0], ivar[0], good, "r", x, y)
    assert lost[0] and (ivar == 0).any()
    np.testing.assert_array_equal(good, ivar[0] > 0)
    assert not tile.mask_saturated(img[0], None, good, "r", x + 40, y)[0]
    fit = dict(
        img=img, ivar=ivar, psf=(stamp / stamp.sum()).astype(np.float32)[None],
        cells=np.zeros((1, 1), int), x=x, y=y, rmag=np.array([16.7]),
        flux_radius=np.array([4.0]), fr_star=2.0, noise_corr=np.ones(1), backend="cpu",
    )
    star, _ = fit_tile_arrays(**fit, point=lost)
    assert star["re_arcsec"][0] == 0.0
    np.testing.assert_allclose(star["flux"][0, 0], 2e5, rtol=0.02)


@pytest.mark.parametrize("fill, rings", [(5e5, True), (7e4, False), (2e4, False)])
def test_saturated_pixels_are_masked_before_the_bands_are_read(
    tmp_path, monkeypatch, fill, rings
):
    """A star's saturated i pixels, and the ringing around them, are in neither the
    halo model nor the planes of the aperture photometry; a Gaia star that r has
    lost is a point."""
    pytest.importorskip("pyarrow")
    monkeypatch.setenv("SP_THREADS", "1")
    rng = np.random.default_rng(9)
    size = 600
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.diag([-PIX_SCALE, PIX_SCALE]) / 3600.0
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    unit = np.ones((size, size), dtype=np.float32)
    hdr = fits.PrimaryHDU(unit, wcs.to_header()).header

    yy, xx = np.mgrid[:size, :size]
    r_img, i_img = rng.normal(size=(2, size, size)).astype(np.float32)
    # The bright star at the centre, and a fill alone in empty sky.
    lost = (np.hypot(xx - 300, yy - 300) < 35) | (np.hypot(xx - 80, yy - 500) < 3)
    near = maximum_filter(lost, 11)
    if rings:
        i_img[maximum_filter(lost, 9)] = -5e4
    i_img[lost] = fill
    r_img += 9e3 * np.exp(-((xx - 300) ** 2 + (yy - 300) ** 2) / (2 * 2.5**2))
    ra, dec = wcs.all_pix2world([300.0, 450.0], [300.0, 420.0], 0)
    np.savez(
        tmp_path / "det.npz", NUMBER=np.array([1, 2]), XWIN_WORLD=ra, YWIN_WORLD=dec,
        MAG_AUTO=np.array([17.0, 22.0]), FLUX_RADIUS=np.full(2, 3.0),
        FLAGS=np.array([4, 0]), GAIA_STAR=np.array([True, False]),
    )
    np.savez(tmp_path / "gaia.npz", ra=ra[:1], dec=dec[:1], phot_g_mean_mag=[17.0])
    psf = np.broadcast_to(_gaussian_psf(21, 2.5), (tile.PSF_CELLS**2, 21, 21))
    TractorPhotometry(
        tmp_path / "det.npz", "123.456", [], tmp_path / "out.parquet",
        bands=("r", "i"), backend="cpu", prepared_dir=tmp_path,
        gaia_cat=tmp_path / "gaia.npz",
        preloaded={"r": (r_img, unit, hdr), "i": (i_img, unit, hdr)},
    ).process(psf_override={"r": psf, "i": psf})

    image, ivar = (np.load(tmp_path / f"i_{k}.npy") for k in ("image", "ivar"))
    assert not ivar[lost].any()
    if rings:
        assert not ivar[near].any()
    seen = ivar > 0.0
    assert seen[~maximum_filter(near, 21)].all()
    assert np.abs(image[seen]).max() < 10.0
    table, _ = calibration.read_tractor_parquet(tmp_path / "out.parquet")
    assert table["TRACTOR_RE"][0] == 0.0


def test_pixel_scale_from_coadd_header_and_fallback(tmp_path):
    """pixel_scale_arcsec reads WCS scale from the coadd header and falls back
    to PIX_SCALE when no celestial WCS is present; TractorPhotometry uses it."""
    pytest.importorskip("pyarrow")
    assert tile.pixel_scale_arcsec(fits.Header()) == pytest.approx(PIX_SCALE)

    custom_scale = 0.25
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [64.0, 64.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-custom_scale, 0.0], [0.0, custom_scale]]) / 3600.0
    hdr = wcs.to_header()
    assert tile.pixel_scale_arcsec(hdr) == pytest.approx(custom_scale, rel=1e-6)

    rng = np.random.default_rng(17)
    ny, nx = 128, 128
    psf = _gaussian_psf(21, 2.0)
    psf_k = jax_backend.precompute_psf_k(psf[None], jax_backend.fft_size(32))
    img = rng.normal(0.0, 0.2, (ny, nx)).astype(np.float32)
    th = np.array([[0.0, 0.0, np.log(2.5), 1.2, 0.0, 0.0]], dtype=np.float32)
    stamp = _render_scene(
        th, np.array([[800.0]], dtype=np.float32), [16.0], [16.0], psf_k, 32
    )[0]
    img[48:80, 48:80] += stamp
    iv = np.full((ny, nx), 25.0, dtype=np.float32)

    fits.PrimaryHDU(data=img, header=hdr).writeto(
        tmp_path / "CFIS.254.287.r.fits"
    )
    fits.PrimaryHDU(data=iv, header=hdr).writeto(
        tmp_path / "CFIS.254.287.r.weight.fits"
    )

    ra, dec = wcs.all_pix2world([64.0], [64.0], 0)
    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=np.array([20.5]),
        FLUX_RADIUS=np.array([3.2]),
        FLAGS=np.array([0], dtype=np.int32),
    )
    out_pq = tmp_path / "tractor_phot-254-287.parquet"
    meta = TractorPhotometry(
        det_cat_path=det_path,
        tile_id="254.287",
        band_dirs=[tmp_path],
        output_path=out_pq,
        bands=("r",),
        backend="cpu",
    ).process(
        psf_override={"r": np.repeat(psf[None], tile.PSF_CELLS**2, axis=0)}
    )

    assert meta["pix_scale_arcsec"] == pytest.approx(custom_scale, rel=1e-6)
    import pyarrow.parquet as pq

    tbl = pq.read_table(out_pq)
    assert float(tbl["TRACTOR_RE"][0].as_py()) == pytest.approx(
        2.5 * custom_scale, rel=0.15
    )
    assert meta["band_info"]["r"]["psf_fwhm_med"] == pytest.approx(
        tile.psf_fwhm_pix(psf) * custom_scale, rel=1e-5
    )


def test_fixed_neighbor_template_cache_matches_vmap():
    """Skipping _template_one for fixed (free=False) neighbours in CPU
    one_by_one mode and band-by-band _slopes match batched vmap parity."""
    rng = np.random.default_rng(101)
    stamp_s = 32
    fft_n = jax_backend.fft_size(stamp_s)
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.7, 2.1, 2.5)])
    psf_k = jax_backend.precompute_psf_k(psfs[None], fft_n)
    x0 = np.array([[15.5, 22.0]], dtype=np.float32)
    y0 = np.array([[16.0, 17.5]], dtype=np.float32)
    th_true = np.array(
        [
            [0.2, -0.1, np.log(2.2), 1.5, 0.1, -0.05],
            [0.0, 0.0, np.log(1.8), 1.2, 0.0, 0.0],
        ],
        dtype=np.float32,
    )
    img = _render_scene(
        th_true,
        np.array([[700.0, 900.0, 1100.0], [300.0, 350.0, 400.0]], np.float32),
        x0[0],
        y0[0],
        psf_k[0],
        stamp_s,
    )
    data = (img + rng.normal(0.0, 0.5, img.shape).astype(np.float32))[None]
    ivar = np.full_like(data, 4.0)
    th0 = np.array(
        [
            [
                [0.0, 0.0, np.log(1.9), 1.2, 0.0, 0.0],
                [0.0, 0.0, np.log(1.8), 1.2, 0.0, 0.0],
            ]
        ],
        dtype=np.float32,
    )
    active = np.array([[True, True]])
    free = np.array([[True, False]])
    point = np.zeros_like(active)

    out_one = jax_backend.fit_scenes(
        data, ivar, psfs[None], x0, y0, th0, point, active, free=free,
        n_iter=15, chunk=1,
    )
    out_bat = jax_backend.fit_scenes(
        data, ivar, psfs[None], x0, y0, th0, point, active, free=free,
        n_iter=15, chunk=8,
    )
    np.testing.assert_allclose(out_one["flux"], out_bat["flux"], rtol=1e-5, atol=1e-4)
    np.testing.assert_allclose(
        out_one["flux_var_tot"], out_bat["flux_var_tot"], rtol=1e-4
    )
    np.testing.assert_allclose(out_one["theta"], out_bat["theta"], atol=3e-5)


def test_block_sum_numba_matches_numpy():
    """Numba 5x5 block reduction in calibrate_band matches NumPy reshape."""
    rng = np.random.default_rng(9)
    img = rng.normal(0.0, 2.0, (53, 57)).astype(np.float32)
    sky = rng.random((53, 57)) > 0.1
    blk, gblk = tile._get_block_sum_numba()(img, sky, 5)
    ref_blk = img[:50, :55].reshape(10, 5, 11, 5).sum(axis=(1, 3))
    ref_gblk = sky[:50, :55].reshape(10, 5, 11, 5).all(axis=(1, 3))
    np.testing.assert_allclose(blk, ref_blk, rtol=1e-6, atol=1e-6)
    np.testing.assert_array_equal(gblk, ref_gblk)


def test_compile_cache_concurrent_workers_no_warning(tmp_path):
    """Concurrent workers sharing an empty SP_JAX_CACHE_DIR compile cleanly
    without truncated-entry warnings and return identical fits."""
    import os
    import subprocess
    import sys

    cache_dir = tmp_path / "jax-cache"
    cache_dir.mkdir()
    script = """
import os, sys, warnings
import numpy as np
from shapepipe.modules.tractor_package import jax_backend

rng = np.random.default_rng(7)
s = 32
psf = np.exp(-0.5 * ((np.arange(15) - 7)[:, None]**2 + (np.arange(15) - 7)[None, :]**2) / 4.0)
psf = (psf / psf.sum()).astype(np.float32)
data = rng.normal(0.0, 0.5, (2, 1, s, s)).astype(np.float32)
data[:, 0, 12:20, 12:20] += 50.0
ivar = np.full_like(data, 4.0)
x0 = np.full((2, 1), 16.0, np.float32)
y0 = np.full((2, 1), 16.0, np.float32)
th0 = np.tile(np.array([0.0, 0.0, np.log(2.0), 1.2, 0.0, 0.0], np.float32), (2, 1, 1))
active = np.ones((2, 1), bool)
point = np.zeros((2, 1), bool)
out = jax_backend.fit_scenes(
    data, ivar, np.stack(2 * [psf[None]]), x0, y0, th0, point, active, n_iter=8, chunk=1, model_err=0.05
)
print(f"FLUX={out['flux'][0, 0]:.6f}")
"""
    env = {
        **os.environ,
        "SP_JAX_CACHE_DIR": str(cache_dir),
        "JAX_PLATFORMS": "cpu",
        "XLA_FLAGS": "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1",
        "OMP_NUM_THREADS": "1",
    }
    procs = [
        subprocess.Popen(
            [sys.executable, "-c", script],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for _ in range(4)
    ]
    results = [p.communicate(timeout=120) for p in procs]
    fluxes = []
    for p, (out, err) in zip(procs, results):
        assert p.returncode == 0, f"worker failed: {err}"
        assert "Error reading persistent compilation cache entry" not in err, err
        assert "incomplete or truncated stream" not in err, err
        line = [ln for ln in out.splitlines() if ln.startswith("FLUX=")][0]
        fluxes.append(line)
    assert len(set(fluxes)) == 1
    assert any(p.name.endswith("-cache") for p in cache_dir.iterdir())


def test_atomic_lru_cache_put_and_compile_lock_exception(tmp_path, monkeypatch):
    """Atomic LRUCache.put leaves no temp files and _compile_lock does not
    cache a failed compile key."""
    from jax._src.lru_cache import LRUCache

    from shapepipe.utilities import jax_cache

    jax_cache.write_atomically()
    cache = LRUCache(str(tmp_path), max_size=-1)
    cache.put("k1", b"payload-1")
    assert cache.get("k1") == b"payload-1"
    assert not [p for p in tmp_path.iterdir() if p.name.endswith(".tmp")]
    # Subsequent put for an existing key is a no-op.
    cache.put("k1", b"different")
    assert cache.get("k1") == b"payload-1"

    monkeypatch.setenv("SP_JAX_CACHE_DIR", str(tmp_path))
    tag = (str(tmp_path), "failing_key")
    jax_backend._COMPILED_CACHE_KEYS.discard(tag)
    with pytest.raises(RuntimeError, match="boom"):
        with jax_backend._compile_lock("failing_key"):
            raise RuntimeError("boom")
    assert tag not in jax_backend._COMPILED_CACHE_KEYS
    with jax_backend._compile_lock("failing_key"):
        pass
    assert tag in jax_backend._COMPILED_CACHE_KEYS
    jax_backend._COMPILED_CACHE_KEYS.discard(tag)


def test_tractor_exposure_r_psf_seeing_jump_and_wing_scale(tmp_path):
    """Exposure-summed r PSF with with_wing removes seeing-jump flux steps,
    recovers full winged flux with ZPCORR_r=1.0, and round-trips through r_psf_path."""
    pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq
    from shapepipe.modules.ngmix_package.exposures import WING_SIZE, with_wing
    from shapepipe.modules.tractor_package.tractor import save_r_psf

    ny, nx = 400, 400
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [200.0, 200.0]
    wcs.wcs.crval = [180.0, 30.0]
    wcs.wcs.cd = np.array([[-PIX_SCALE, 0.0], [0.0, PIX_SCALE]]) / 3600.0
    hdr = wcs.to_header()

    # Build two Moffat PSFs with realistic extended power-law wings (101x101).
    def moffat_winged(fwhm):
        yy, xx = np.mgrid[-25:26, -25:26].astype(np.float64)
        alpha = fwhm / (2.0 * np.sqrt(2.0 ** (1.0 / 2.5) - 1.0))
        p51 = (1.0 + (xx * xx + yy * yy) / (alpha * alpha)) ** -2.5
        p51 /= p51.sum()
        w101 = with_wing(p51[None], None, WING_SIZE)[0]
        c = WING_SIZE // 2
        core = w101[c - 20 : c + 21, c - 20 : c + 21].copy()
        yc, xc = np.mgrid[-20:21, -20:21]
        core[np.hypot(xc, yc) >= 20.5] = 0.0
        f_in = float(core.sum())
        return w101, (core / f_in).astype(np.float32), np.float32(1.0 / f_in)

    w_sharp, p_sharp, ws_sharp = moffat_winged(2.8)
    w_broad, p_broad, ws_broad = moffat_winged(5.2)
    assert ws_broad > 1.01
    assert ws_broad > ws_sharp > 1.002

    # Place 6 isolated stars on the sharp half (x < 200) and 6 on the broad half (x >= 200)
    # with identical true flux = 20000 ADU (well inside linear regime < SATURATED['r']
    # and inside select_stars's 18.0 < MAG_AUTO < 20.5 window so psf_star_scatter runs).
    true_adu = 20000.0
    xs = np.array([75, 115, 155, 75, 115, 155, 245, 285, 325, 245, 285, 325], dtype=np.float64)
    ys = np.array([100, 100, 100, 300, 300, 300, 100, 100, 100, 300, 300, 300], dtype=np.float64)
    grp = (xs >= 200.0).astype(np.int32)
    img_r = np.zeros((ny, nx), dtype=np.float32)
    h101 = WING_SIZE // 2
    for xi, yi, gi in zip(xs, ys, grp):
        ix, iy = int(xi), int(yi)
        stamp = w_sharp if gi == 0 else w_broad
        img_r[iy - h101 : iy + h101 + 1, ix - h101 : ix + h101 + 1] += true_adu * stamp
    rng = np.random.default_rng(7)
    img_r += rng.normal(0.0, 0.05, (ny, nx)).astype(np.float32)
    wt_r = np.full((ny, nx), 400.0, dtype=np.float32)

    fits.PrimaryHDU(data=img_r, header=hdr).writeto(tmp_path / "CFIS.123.456.r.fits")
    fits.PrimaryHDU(data=wt_r, header=hdr).writeto(tmp_path / "CFIS.123.456.r.weight.fits")

    ra, dec = wcs.all_pix2world(xs, ys, 0)
    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=np.full(len(xs), 19.2),
        FLUX_RADIUS=np.where(grp == 0, 1.5, 2.7),
        FLAGS=np.zeros(len(xs), dtype=np.int32),
        STAR_FLAG=np.ones(len(xs), dtype=bool),
    )

    r_psf = {
        "psf": np.stack([p_sharp, p_broad], axis=0),
        "index": grp,
        "wing_scale": np.array([ws_sharp, ws_broad], dtype=np.float32),
    }
    out_mem = tmp_path / "phot_mem.parquet"
    meta_mem = TractorPhotometry(
        det_path, "123.456", [tmp_path], out_mem, bands=("r",), backend="cpu", r_psf=r_psf
    ).process()
    assert meta_mem["band_info"]["r"]["psf_source"] == "exposure_psf"
    assert meta_mem["ZPCORR_r"] == 1.0
    assert meta_mem["band_info"]["r"]["psf_wing_factor_med"] > 1.002
    assert meta_mem["band_info"]["r"]["psf_flux_scatter"] < 0.01

    r_psf_file = save_r_psf(tmp_path / "r_psf.npz", r_psf)
    out_file = tmp_path / "phot_file.parquet"
    TractorPhotometry(
        det_path, "123.456", [tmp_path], out_file, bands=("r",), backend="cpu", r_psf_path=r_psf_file
    ).process()

    t_mem = pq.read_table(out_mem)
    t_file = pq.read_table(out_file)
    sw_mem = t_mem["FLUX_SW_r"].to_numpy()
    sw_file = t_file["FLUX_SW_r"].to_numpy()
    np.testing.assert_allclose(sw_mem, sw_file, rtol=1e-6)

    true_ujy = true_adu * 10.0 ** (-0.4 * (BAND_ZP["r"] - 23.9))
    # Both halves recover true full-wing flux within 1% and agree across the jump.
    np.testing.assert_allclose(np.median(sw_mem[grp == 0]) / true_ujy, 1.0, atol=0.01)
    np.testing.assert_allclose(np.median(sw_mem[grp == 1]) / true_ujy, 1.0, atol=0.01)
    assert abs(np.median(sw_mem[grp == 0]) - np.median(sw_mem[grp == 1])) / true_ujy < 0.008


def test_plan_scenes_caps_crowded_clumps_without_touching_uncrowded_targets():
    """Targets with >= crowded_n100 neighbours inside 100 px drop to S<=32,
    bin=1, K<=4 with fixed neighbour shapes; uncrowded targets stay identical."""
    rng = np.random.default_rng(42)
    n_clump = 65
    ang = rng.uniform(0.0, 2.0 * np.pi, size=n_clump)
    rad = np.sqrt(rng.uniform(0.0, 1.0, size=n_clump)) * 35.0
    xc = 200.0 + rad * np.cos(ang)
    yc = 200.0 + rad * np.sin(ang)
    mc = rng.uniform(18.0, 22.0, size=n_clump)
    rc = np.full(n_clump, 7.0)  # bright extended sources that would normally promote to S=96

    # Two uncrowded sources far away: one bright extended (S=96, bin=2) and its neighbour.
    xu = np.array([1200.0, 1218.0])
    yu = np.array([1200.0, 1205.0])
    mu = np.array([18.2, 23.0])
    ru = np.array([8.0, 2.5])

    x = np.concatenate([xc, xu])
    y = np.concatenate([yc, yu])
    rmag = np.concatenate([mc, mu])
    re_pix = np.concatenate([rc, ru])
    s_sizes = scenes.stamp_size(rmag, re_pix)
    b_factors = scenes.bin_factor(rmag, re_pix, fr_star=2.0)

    capped = scenes.plan_scenes(
        x, y, rmag, s_sizes, re_pix=re_pix, bin_factors=b_factors
    )
    uncapped = scenes.plan_scenes(
        x, y, rmag, s_sizes, re_pix=re_pix, bin_factors=b_factors, crowded_n100=0
    )

    by_idx_cap = {
        int(idx): (bk, row)
        for bk in capped
        for row, idx in enumerate(bk.idx)
    }
    by_idx_unc = {
        int(idx): (bk, row)
        for bk in uncapped
        for row, idx in enumerate(bk.idx)
    }

    # Every crowded target is capped to S=32, bin=1, K<=4 with fixed neighbour shapes.
    for i in range(n_clump):
        bk, row = by_idx_cap[i]
        assert bk.S == 32
        assert bk.bin == 1
        assert bk.K <= 4
        assert bk.dropped[row]
        assert bk.free[row, 0]
        assert not np.any(bk.free[row, 1:])

    # Uncrowded targets match the uncapped plan bit-for-bit.
    for i in (n_clump, n_clump + 1):
        bk_c, r_c = by_idx_cap[i]
        bk_u, r_u = by_idx_unc[i]
        assert (bk_c.S, bk_c.K, bk_c.bin) == (bk_u.S, bk_u.K, bk_u.bin)
        np.testing.assert_array_equal(bk_c.nbr[r_c], bk_u.nbr[r_u])
        np.testing.assert_array_equal(bk_c.free[r_c], bk_u.free[r_u])
        np.testing.assert_array_equal(bk_c.x0[r_c], bk_u.x0[r_u])
        np.testing.assert_array_equal(bk_c.y0[r_c], bk_u.y0[r_u])
        assert bk_c.dropped[r_c] == bk_u.dropped[r_u]


def test_drop_band_with_wcs_mismatch(tmp_path, caplog):
    """A secondary band whose WCS grid differs from band 0 (e.g. a shifted
    archive coadd) is dropped with a warning rather than aborting the tile,
    leaving the remaining bands' photometry unchanged and invalidating any
    prepared HSC pickle for that band."""
    from shapepipe.utilities.hsc import HscCoadd, TooFewMatches

    rng = np.random.default_rng(3185)
    size = 256
    tile_dir = tmp_path / "tiles"
    tile_dir.mkdir()

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [size / 2.0, size / 2.0]
    wcs.wcs.crval = [150.14290277, 2.5]
    wcs.wcs.cd = np.array([[-PIX_SCALE / 3600.0, 0.0], [0.0, PIX_SCALE / 3600.0]])
    hdr = wcs.to_header()

    n_star, n_gal = 16, 4
    n_tot = n_star + n_gal
    xs = rng.uniform(45.0, size - 45.0, size=n_tot)
    ys = rng.uniform(45.0, size - 45.0, size=n_tot)
    ra, dec = wcs.all_pix2world(xs, ys, 0)
    is_star = np.arange(n_tot) < n_star
    mag_auto = np.where(is_star, rng.uniform(18.5, 20.2, size=n_tot), 21.0)
    flux_rad = np.where(is_star, 2.0, 3.2)

    for b, fname, sig in (
        ("r", "CFIS.300.185.r.fits", 1.8),
        ("u", "CFIS.300.185.u.fits", 2.2),
    ):
        img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
        psf = _gaussian_psf(21, sig)
        for idx in range(n_tot):
            amp = 10.0 ** (-0.4 * (mag_auto[idx] - BAND_ZP[b]))
            ix, iy = int(round(xs[idx])), int(round(ys[idx]))
            stamp = (
                psf * amp
                if is_star[idx]
                else _gaussian_psf(21, sig * 1.3) * amp
            )
            img[iy - 10 : iy + 11, ix - 10 : ix + 11] += stamp
        fits.PrimaryHDU(data=img, header=hdr).writeto(tile_dir / fname)
        fits.PrimaryHDU(data=np.ones_like(img), header=hdr).writeto(
            tile_dir / fname.replace(".fits", ".weight.fits")
        )

    # Shifted WHIGS g coadd: CRVAL1 offset by -1 tile (-0.5005 deg) like Dec row 185.
    bad_hdr = hdr.copy()
    bad_hdr["CRVAL1"] = 149.64242643
    g_img = rng.normal(0.0, 1.0, size=(size, size)).astype(np.float32)
    g_mask = np.zeros((size, size), dtype=np.int32)
    g_var = np.ones((size, size), dtype=np.float32)
    mhdr = bad_hdr.copy()
    mhdr["MP_NO_DATA"] = 0
    g_path = tile_dir / "calexp-CFIS_300_185.fits"
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(data=g_img, header=bad_hdr),
            fits.ImageHDU(data=g_mask, header=mhdr),
            fits.ImageHDU(data=g_var, header=bad_hdr),
        ]
    ).writeto(g_path)

    # Also write a prepared hsc_g.pkl to verify it is invalidated on WCS drop.
    prep_dir = tmp_path / "prepared"
    prep_dir.mkdir()
    HscCoadd(g_path).save_prepared(prep_dir / "hsc_g.pkl", offset=None)

    det_path = tmp_path / "det.npz"
    np.savez(
        det_path,
        NUMBER=np.arange(1, n_tot + 1, dtype=np.int64),
        XWIN_WORLD=ra,
        YWIN_WORLD=dec,
        MAG_AUTO=mag_auto,
        FLUX_RADIUS=flux_rad,
        FLAGS=np.zeros(n_tot, dtype=np.int32),
        STAR_FLAG=is_star,
    )

    out_with_g = tmp_path / "with_g.parquet"
    with caplog.at_level(logging.WARNING):
        meta_with = TractorPhotometry(
            det_path,
            "300.185",
            [tile_dir],
            out_with_g,
            bands=("r", "u", "g"),
            backend="cpu",
            prepared_dir=prep_dir,
        ).process()

    out_no_g = tmp_path / "no_g.parquet"
    TractorPhotometry(
        det_path,
        "300.185",
        [tile_dir],
        out_no_g,
        bands=("r", "u"),
        backend="cpu",
    ).process()

    assert meta_with["bands_present"] == ["r", "u"]
    assert meta_with["band_info"]["g"] == {"dropped": "wcs_mismatch"}
    assert any(
        "300.185" in rec.message
        and "band g WCS grid differs from r" in rec.message
        and "dropping g" in rec.message
        for rec in caplog.records
    )

    with pytest.raises(TooFewMatches, match="WCS grid differs"):
        HscCoadd.load_prepared(prep_dir / "hsc_g.pkl")

    cols_with, _ = calibration.read_tractor_parquet(out_with_g)
    cols_no, _ = calibration.read_tractor_parquet(out_no_g)
    assert not cols_with["OK_g"].any()
    assert np.all(np.isnan(cols_with["FLUX_g"]))
    assert np.all(np.isnan(cols_with["FLUX_SW_g"]))
    assert cols_with["OK_r"].all() and cols_with["OK_u"].all()
    for col in ("FLUX_r", "FLUX_u", "FLUX_SW_r", "FLUX_SW_u", "TRACTOR_RE"):
        np.testing.assert_allclose(cols_with[col], cols_no[col], rtol=1e-6)

