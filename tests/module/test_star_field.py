"""Known-answer tests of the star field (``psfex_reg_prior: joint_stars``)."""

import galsim
import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.psfex_interp_package.psfex_interp import (
    native_psf_stamps,
    on_ccd_grid,
    star_field_stamps,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_field as sf
from shapepipe.modules.psfex_reg_runner import split_star_paths

SAMPLING = 0.7


def _model_stamp(g1=0.0, g2=0.0, fwhm=4.0, n=73):
    """Moffat PSF on the grid of a PSFEx model."""
    psf = galsim.Moffat(beta=3.5, fwhm=fwhm).shear(g1=g1, g2=g2)
    return psf.drawImage(nx=n, ny=n, scale=SAMPLING, method="sb", dtype=float).array


def _native(stamps):
    return native_psf_stamps(np.asarray(stamps), SAMPLING, np.zeros((len(stamps), 2)))


def test_stamp_derivatives_move_the_moments_by_what_is_asked():
    """A correction of (g1, g2, ln T) read off the rendered stamp is the one
    asked for to 3%, and the flux stays."""
    base = _model_stamp(g1=0.03, g2=-0.02)
    asked = np.array([[0.006, 0, 0], [0, -0.006, 0], [0, 0, 0.02], [0.004, 0.003, -0.01]])
    corrected = base + np.tensordot(asked, sf.stamp_derivatives(base), axes=(1, 0))
    got = sf.relative(sf.moments(_native(corrected)), sf.moments(_native(base[None])))
    np.testing.assert_allclose(got, asked, atol=6e-4)
    np.testing.assert_allclose(corrected.sum(axis=(1, 2)), base.sum(), rtol=1e-3)


def test_interpolation_error_is_the_posterior_variance():
    """Fields drawn from the prior at stars and targets of three CCDs, one of
    them rotated: the estimate's error is the variance the model predicts."""
    rng = np.random.default_rng(3)
    scales = sf.SCALES["shape"]
    sets = []
    for n in (40, 15):
        parts = [sf.points(c, *rng.uniform(-1, 1, (2, n))) for c in (13, 22, 23)]
        sets.append({q: np.concatenate([p[q] for p in parts]) for q in parts[0]})
    both = {q: np.concatenate([s[q] for s in sets]) for q in sets[0]}
    cov = sf.covariance(both, both, scales)
    root = np.linalg.cholesky(cov + 1e-12 * np.eye(len(cov)))
    n_star, floor, a = 120, *scales["star"]
    snr = 10 ** rng.uniform(1.4, 2.8, n_star)
    noise = np.sqrt(floor**2 + (a / snr) ** 2)
    field = root @ rng.normal(size=(len(cov), 2000))
    values = field[:n_star] + noise[:, None] * rng.normal(size=(n_star, 2000))
    (estimate,) = sf.interpolate(sets[0], values, snr, [sets[1]], scales)
    measured = np.mean((estimate - field[n_star:]) ** 2)
    data = cov[:n_star, :n_star] + np.diag(noise**2)
    cross = cov[n_star:, :n_star]
    posterior = cov[n_star:, n_star:] - cross @ np.linalg.solve(data, cross.T)
    assert measured == pytest.approx(np.trace(posterior) / 45, rel=0.05)


def test_failed_nodes_come_from_the_fit():
    u, v = sf.grid_nodes()
    design = reg.ortho_design(u, v)
    shapes = design @ np.random.default_rng(1).normal(size=(6, 3))
    broken = shapes.copy()
    broken[::5] = np.nan
    np.testing.assert_allclose(sf.fill_failed(broken, design), shapes, atol=1e-12)
    broken[: len(u) * 2 // 3] = np.nan
    assert sf.fill_failed(broken, design) is None


def _star_catalogue(path, pos, g_true, snr, masked, rng, fwhm=None):
    """SExtractor-like catalogue of PSF stars, some with a masked corner."""
    vignets = np.empty((len(pos), 51, 51), dtype=np.float32)
    for i, (p, g) in enumerate(zip(pos, g_true)):
        centre = np.floor(p - 1 + 0.49999)
        offset = (p - 1 - centre)[None]
        stamp = _model_stamp(*g, **({} if fwhm is None else {"fwhm": fwhm[i]}))
        image = native_psf_stamps(stamp[None], SAMPLING, offset)[0]
        noise = np.sqrt(np.sum(image**2)) / snr
        vignets[i] = image + noise * rng.normal(size=image.shape)
    vignets[masked, :6, :6] = -1e30
    cols = [
        fits.Column(name=n, format="D", array=a)
        for n, a in (
            ("XWIN_IMAGE", pos[:, 0]),
            ("YWIN_IMAGE", pos[:, 1]),
            ("X_IMAGE", pos[:, 0]),
            ("Y_IMAGE", pos[:, 1]),
            ("SNR_WIN", np.full(len(pos), float(snr))),
        )
    ]
    cols.append(fits.Column(name="VIGNET", format="2601E", dim="(51,51)", array=vignets))
    table = fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)


@pytest.mark.parametrize("ccd", [4, 22])  # rotated, and not
def test_star_field_recovers_a_wave_the_model_lacks(tmp_path, ccd):
    """Stars carry an ellipticity wave a constant model cannot follow. With the
    correction the PSF follows it, on rotated CCDs too; masked pixels do not
    cost a star; and the held-out grid does not depend on the reserve stars."""
    rng = np.random.default_rng(ccd)

    def wave(pos):
        u, v = reg.ccd_coordinates(pos)
        return np.column_stack([0.008 * np.sin(4 * v + u), 0.006 * np.cos(4 * v)])

    modes = np.zeros((6, 73, 73))
    modes[0] = _model_stamp()
    grids = []
    for run in range(2):
        paths = {}
        pos = rng.uniform([50, 50], [2000, 4550], (110, 2)) if run == 0 else pos
        for name, s, sign in (
            ("train", slice(0, 80), 1),
            ("reserve", slice(80, 110), 1 - 2 * run),
        ):
            paths[name] = str(tmp_path / f"{name}{run}.fits")
            _star_catalogue(
                paths[name],
                pos[s],
                sign * wave(pos[s]),
                1500,
                np.arange(len(pos[s])) % 2 == 0,
                np.random.default_rng(9),
            )
        ccds = {
            ccd: {"modes": modes, "sampling": SAMPLING, "accepted": pos[:80], **paths}
        }
        grids.append(sf.star_fields(ccds)[ccd])
    np.testing.assert_array_equal(grids[0][1], grids[1][1])
    np.testing.assert_array_equal(grids[0][2], grids[0][0])
    np.testing.assert_array_equal(grids[0][3], grids[0][1])
    assert np.abs(grids[0][0] - grids[1][0]).max() > 1e-3

    psf = fits.HDUList([fits.PrimaryHDU()])
    sf.write_star_field(psf, grids[0], modes[0])
    at = rng.uniform([200, 300], [1850, 4300], (40, 2))
    for slot in (0, 1):
        stamps = modes[0] + star_field_stamps(psf, at, slot)
        g = sf.moments(_native(stamps))[:, :2]
        assert np.std(g - wave(at)) < 0.3 * np.std(wave(at))
    np.testing.assert_allclose(
        on_ccd_grid(grids[0][0], at)[:, :2], g, atol=3e-3
    )


def test_star_field_follows_size_and_keeps_the_mean(tmp_path):
    """Stars 2% larger than the model on average, with a wave on top: the
    correction follows the wave and leaves the mean size to the model."""
    rng = np.random.default_rng(5)
    modes = np.zeros((6, 73, 73))
    modes[0] = _model_stamp()
    pos = rng.uniform([50, 50], [2000, 4550], (110, 2))

    def wave(pos):
        return 0.03 * np.sin(4 * reg.ccd_coordinates(pos)[1])

    paths = {}
    for name, s in (("train", slice(0, 80)), ("reserve", slice(80, 110))):
        paths[name] = str(tmp_path / f"{name}.fits")
        size = 4.0 * np.exp((wave(pos[s]) + 0.02) / 2)
        _star_catalogue(
            paths[name], pos[s], np.zeros((len(pos[s]), 2)), 1500, [], rng, fwhm=size
        )
    ccds = {22: {"modes": modes, "sampling": SAMPLING, "accepted": pos[:80], **paths}}
    for grid, n in zip(sf.star_fields(ccds)[22], (110, 80)):
        got = on_ccd_grid(grid, pos[:n])[:, 2]
        assert abs(got.mean()) < 2e-3
        assert np.std(got - wave(pos[:n])) < 0.3 * np.std(wave(pos[:n]))


@pytest.mark.parametrize("train", [80, 90])
def test_star_catalogues_are_told_apart_at_either_split(train):
    a, b = (f"/x/star_split_ratio_{r}-2243443-{{}}.fits" for r in (train, 100 - train))
    paths = [a.format(0), b.format(0), "/x/psfex_cat-2243443-0.cat",
             f"/x/star_split_ratio_{train}-2243443-0.psf", a.format(1), b.format(1)]
    assert split_star_paths(paths) == [[a.format(0), a.format(1)], [b.format(0), b.format(1)]]
