"""Every stage that runs on a GPU gives the same numbers there as on a CPU.

A stage runs on one input with up to three engines: the one that runs it on a
CPU (SciPy, NumPy or numba; the pixel PSF has none), JAX on the CPU and JAX on
the GPU. Each case compares two of them; the cases with the GPU are skipped
where JAX sees none.

Two engines differ by rounding, so each bound is a rounding error: the
precision the stage computes in (``EPS32`` for float32) times the size of the
quantities it adds, times a small factor for the number of operations. Fitted
quantities are compared in units of their own error. Where a stage iterates
in float32, the engines stop at different points of the same minimum: the
fits are compared at the same parameters first, and then by how far apart the
stopping points are in the fit's own objective.

``pytest -rP`` prints each comparison's largest difference and bound.
"""

import contextlib
import functools
import os
import tempfile
import threading
from multiprocessing.connection import Listener

import galsim  # noqa: F401 - loaded before jax, as the runners do
import jax
import numpy as np
import pytest

from shapepipe.modules.frostz_package.frostz import FrostzBundle
from shapepipe.modules.jax_psf_package import gp_kernel, pipeline
from shapepipe.modules.ngmix_package.gpu_server import Server
from shapepipe.modules.ngmix_package.ngmix import (
    METACAL_TYPES,
    make_backend,
)
from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.modules.tractor_package import (
    fit_tile_arrays,
    jax_backend,
)
from shapepipe.modules.tractor_package.constants import NPAR, PRIOR_SIG
from tests.module import test_ngmix_hsc_z as hsc_z_cases
from tests.module import test_ngmix_jax_backend as metacal_cases
from tests.module import test_ngmix_per_image as per_image_cases
from tests.module.test_frostz import bundle_path  # noqa: F401 - fixture
from tests.module.test_stack5_standalone import _write_synthetic_star_ldac
from tests.module.test_tractor import _gaussian_psf, _render_scene

pytestmark = pytest.mark.usefixtures("small_jax_batches")

EPS32 = np.finfo(np.float32).eps


def _sees_a_gpu():
    return any(d.platform == "gpu" for d in jax.devices())


def pairs(*engines):
    """Run a test once per two of ``engines``, as its argument ``pair``."""
    gpu = pytest.mark.skipif("not _sees_a_gpu()", reason="JAX sees no GPU")
    return pytest.mark.parametrize("pair", [
        pytest.param((a, b), id=f"{a}-{b}", marks=gpu if b == "gpu" else ())
        for i, a in enumerate(engines) for b in engines[i + 1:]
    ])


def _device(platform):
    return jax.devices(platform)[0]


def _within(what, difference, bound):
    """Assert that every ``|difference|`` is below its ``bound``."""
    difference = np.abs(np.asarray(difference, float))
    bound = np.broadcast_to(bound, difference.shape)
    print(f"{what}: largest difference {difference.max():.2g}, at most"
          f" {(difference / bound).max():.2g} of its bound"
          f" ({bound.min():.2g} to {bound.max():.2g})")
    assert (difference <= bound).all(), what


# --------------------------------------------------------------------------- #
# Pixel PSF
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def star_catalogues(tmp_path_factory):
    """Two CCDs' training and held-out star catalogues."""
    out = tmp_path_factory.mktemp("stars")
    rng = np.random.default_rng(7)
    paths = {90: [], 10: []}
    for ccd in (5, 22):
        for percent, n_stars in ((90, 32), (10, 8)):
            path = out / f"star_split_ratio_{percent}-2236653-{ccd}.fits"
            _write_synthetic_star_ldac(path, ccd, rng, n_stars=n_stars)
            paths[percent].append(str(path))
    return paths


@pytest.mark.parametrize("prior_mode", ["stack5", "stack5_shared_optics"])
@pairs("cpu", "gpu")
def test_pixel_psf_fit(pair, prior_mode, star_catalogues, monkeypatch):
    """The PSF model a CCD's ``.psf`` file is written from.

    The stars have a range of magnitudes and colors, so that the
    brighter-fatter and color terms enter. Everything is float64, and the
    solves amplify its rounding: the Gaussian process's matrices have
    condition numbers of 4e6. On one CPU, changing the last digit of the
    stars' pixels moves the stamps by 1e-11 of their peak and the ellipticity
    and ln T by 5e-13. Two devices may differ by as much: the bound is 1e-10
    of the peak, and 1e-10 in ellipticity and ln T, 1e-7 of the errors the
    fit reports (1e-3 and 8e-3).

    The stamps come from conjugate gradients stopped after a fixed number of
    steps, and how much those amplify the rounding depends on the stars. Of
    three real exposures, one agrees between a CPU and a GPU to 4e-12 of the
    peak and two to 2e-8 and 3e-8, 5e-6 of the ellipticity's error; changing
    the last digit of the pixels on one CPU moves the first by 3e-12 and one
    of the others by 5e-9.

    The Gaussian process's hyperparameters come from an optimizer that stops
    at a relative tolerance of 1e-5. They are compared on their own, and both
    devices then take the first one's, so that the optimizer's stopping point
    does not enter the model's comparison.
    """
    load, fit_hyper = pipeline.load_exposure_from_files, gp_kernel.fit_eb_gp

    def load_with_colors(*args, **kwargs):
        exp = load(*args, **kwargs)
        rng = np.random.default_rng(5)
        exp.mag = rng.uniform(18.4, 22.2, exp.n_stars)
        exp.b_ln = rng.normal(0.0026, 0.006, exp.n_stars)
        exp.v_dcr_45 = rng.normal(0.00475, 3e-4, exp.n_stars)
        exp.chrom_valid = np.ones(exp.n_stars, bool)
        return exp

    monkeypatch.setattr(pipeline, "load_exposure_from_files", load_with_colors)
    first = []

    def stage(platform):
        own = []

        def fit(*args, **kwargs):
            own.append(fit_hyper(*args, **kwargs))
            if platform == pair[0]:
                first.append(own[-1])
            return first[len(own) - 1]

        monkeypatch.setattr(gp_kernel, "fit_eb_gp", fit)
        shared = prior_mode == "stack5_shared_optics"
        entries = pipeline.fit_and_write_nonaffine_exposure(
            star_catalogues[90], star_catalogues[10], {},
            cfg=pipeline.default_shared_optics_config(
                chromatic_mode="phys_prior") if shared else None,
            prior_mode=prior_mode, backend=platform)
        return entries, np.concatenate([np.hstack(h) for h in own])

    (a, hyper_a), (b, hyper_b) = (stage(p) for p in pair)
    _within("GP hyperparameters", hyper_b - hyper_a, 1e-6)
    assert a.keys() == b.keys()
    bound = 1e-10
    for ccd in (5, 22):
        meta_a, meta_b = a[ccd]["meta"], b[ccd]["meta"]
        assert meta_a["n_chrom_valid"] == 80 and meta_a["bf_t"] != 0
        for name in ("B_loc", "stamps"):
            stamp = a[ccd][name]
            _within(f"CCD {ccd} {name}, of peak",
                    (b[ccd][name] - stamp) / np.abs(stamp).max(), bound)
        # STAR_FIELD: g1, g2, ln T and the brighter-fatter coordinate.
        field = b[ccd]["grid"] - a[ccd]["grid"]
        _within(f"CCD {ccd} ellipticity", field[:, :2], bound)
        _within(f"CCD {ccd} ellipticity, of its error",
                field[:, :2] / meta_a["sig_g1"], 1e-7)
        _within(f"CCD {ccd} ln T", field[:, 2], bound)
        _within(f"CCD {ccd} ln T, of its error",
                field[:, 2] / meta_a["sig_t"], 1e-7)
        _within(f"CCD {ccd} brighter-fatter coordinate", field[:, 3:], bound)
        numbers = [k for k, v in meta_a.items() if isinstance(v, float)]
        _within(f"CCD {ccd} header terms",
                [meta_b[k] - meta_a[k] for k in numbers],
                [bound * max(abs(meta_a[k]), 1.0) for k in numbers])


# --------------------------------------------------------------------------- #
# PSF-matched detection image
# --------------------------------------------------------------------------- #

@pairs("scipy", "cpu", "gpu")
def test_detection_image(pair, monkeypatch):
    """Noise and a star 2e4 times the noise of the filtered image.

    float32 Fourier transforms of one cell at a time, with the margin of
    half a PSF stamp around it. A transform of N pixels rounds each output by
    about ``EPS32 sqrt(log2 N)``, 4 ``EPS32`` here, of the largest value it
    takes in; there is one forward and one back. So 8 ``EPS32`` of the
    largest value in the cell and its margin: 0.02 of the noise in the star's
    cell and in the one whose margin the star falls in, 1e-5 of it elsewhere.
    The GPU transforms a row of cells as one batch, and a faint cell's
    rounding there grows with the brightest cell of its row, so with a GPU
    the largest value is the row's.
    """
    rng = np.random.default_rng(11)
    img = rng.normal(size=(256, 256)).astype(np.float32)
    weight = np.ones_like(img)
    weight[:8] = 0.0
    yy, xx = np.mgrid[-7:8, -7:8]
    x, y = (a.ravel() for a in np.meshgrid([32.0, 128.0, 224.0],
                                           [32.0, 128.0, 224.0]))
    psf = np.array([np.exp(-0.5 * ((xx / (1.5 + a / 900)) ** 2
                                   + (yy / (1.5 + b / 900)) ** 2))
                    for a, b in zip(x, y)])
    psf /= psf.sum(axis=(1, 2), keepdims=True)
    grid = {"psf": psf, "x": x, "y": y, "n_exp": np.ones(9, dtype=int)}
    noise = np.sqrt((psf[4] ** 2).sum())
    img[83:98, 130:145] += 2e4 * noise * psf[4] / (psf[4] ** 2).sum()
    engine = dk._detection_image_jax

    def stage(name):
        if name == "scipy":
            return dk.detection_image(img, weight, grid, 15, backend="cpu")
        monkeypatch.setattr(dk, "_resolve_detect_backend", lambda _: "gpu")
        monkeypatch.setattr(dk, "_detection_image_jax",
                            functools.partial(engine, platform=name))
        return dk.detection_image(img, weight, grid, 15)

    a, b = (stage(name) for name in pair)
    assert 1.8e4 < a.max() / noise < 2.2e4
    spans = [[(c0, c1) for c0, c1, _ in dk._cell_spans(np.unique(c), 256)]
             for c in (y, x)]
    largest, margin = np.empty_like(a), 15 // 2
    for r0, r1 in spans[0]:
        for c0, c1 in spans[1]:
            columns = slice(None) if "gpu" in pair else slice(
                max(c0 - margin, 0), c1 + margin)
            largest[r0:r1, c0:c1] = np.abs(
                a[max(r0 - margin, 0):r1 + margin, columns]).max()
    _within("filtered image, in its noise", (b - a) / noise,
            8 * EPS32 * largest / noise)


# --------------------------------------------------------------------------- #
# Tractor photometry
# --------------------------------------------------------------------------- #

NEIGHBOUR = np.array([250, 180, 120], np.float32)


def _tractor_scenes(seed, n_scenes=4, brighter=1):
    """Noisy stamps of two blended galaxies (one, in the first scene) in three
    bands: the arguments of ``fit_scenes`` after the PSF, and the PSF stamps.
    The second galaxy has ``brighter`` times the fluxes ``NEIGHBOUR``."""
    rng = np.random.default_rng(seed)
    size, n_bands, n_src = 32, 3, 2
    psfs = np.stack(
        [_gaussian_psf(21, s, 0.04, -0.02) for s in (1.7, 2.1, 2.7)])[None]
    psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(size))
    active = np.ones((n_scenes, n_src), bool)
    active[0, 1] = False
    x0 = (np.array([15.5, 21.2])
          + rng.uniform(-1, 1, (n_scenes, 2)) * [0.5, 1]).astype(np.float32)
    y0 = (np.array([16.2, 14.4])
          + rng.uniform(-1, 1, (n_scenes, 2)) * [0.5, 1]).astype(np.float32)
    theta = np.array([[0.2, -0.15, np.log(2.2), 1.6, 0.12, -0.08],
                      [-0.1, 0.2, np.log(1.5), 1.0, -0.1, 0.1]], np.float32)
    flux = np.stack([[400, 700, 900], brighter * NEIGHBOUR]).astype(np.float32)
    data = rng.normal(size=(n_scenes, n_bands, size, size)).astype(np.float32)
    for i in range(n_scenes):
        data[i] += _render_scene(
            theta, flux * active[i, :, None], x0[i], y0[i], psf_k[0], size)
    ivar = np.ones_like(data)
    ivar[1, 2, :5, :5] = 0.0
    start = np.zeros((n_scenes, n_src, NPAR), np.float32)
    start[..., 2], start[..., 3] = np.log(1.8), 1.2
    return psfs, dict(
        data=data, ivar=ivar, psf_index=np.zeros(n_scenes, np.int32), x0=x0,
        y0=y0, theta0=start, point=np.zeros_like(active), active=active)


def _fit_scenes(engine, psfs, scenes, **kwargs):
    """``fit_scenes`` and the aperture fluxes, PSF spectra included, on ``engine``."""
    size = scenes["data"].shape[-1]
    sig_w = np.full(len(scenes["data"]), 4.0, np.float32)
    with jax.default_device(_device(engine)):
        psf_k = jax_backend.precompute_psf_k(psfs, jax_backend.fft_size(size))
        return jax_backend.fit_scenes(
            psf_k=psf_k, sig_w=sig_w, device=_device(engine), **scenes, **kwargs)


def _objective(psfs, scenes, i, theta, sky):
    """Scene ``i``'s objective at ``theta`` and the inverse covariance of its
    parameters, from one evaluator with float64 sums."""
    size = scenes["data"].shape[-1]
    n_bands = scenes["data"].shape[1]
    fft_n = jax_backend.fft_size(size)
    active = scenes["active"][i]
    value, hessian, _ = jax_backend._eval_lm(
        theta.astype(float), scenes["theta0"][i].astype(float),
        scenes["x0"][i], scenes["y0"][i], scenes["point"][i], active, active,
        jax_backend.precompute_psf_k(psfs, fft_n)[0],
        scenes["data"][i].reshape(n_bands, -1).astype(float),
        scenes["ivar"][i].reshape(n_bands, -1).astype(float),
        np.ones(n_bands), *jax_backend.kgrid(fft_n),
        jax.numpy.asarray(jax_backend.hankel_table()["s_hat"]), size, fft_n, sky)
    return value, hessian


@pytest.mark.parametrize("brighter", [1, 100])
@pytest.mark.parametrize("sky", [False, True])
@pairs("cpu", "gpu")
def test_tractor_at_the_same_parameters(pair, sky, brighter):
    """Fluxes, errors and chi2 of given galaxy shapes.

    The stamps, templates and sums are float32 and the linear solves float64.
    A source's template, a transform of an interpolated table, is good to 20
    to 60 ``EPS32``, depending on the processor, and so is what its light adds
    to the sums; the bounds take 100. A flux of error s then moves by 100
    ``EPS32`` (F/s) s, with F/s that of the brightest source in the scene:
    8e-4 of s at F/s = 70, 0.04 of s next to a source at 3000. chi2, a sum
    over the pixels, rounds by 20 ``EPS32``, and the light subtracted, off by
    that shift, moves it by up to twice the shift times sqrt(chi2). A variance
    is one over a sum of templates, bound 1e-5; the variance with the shapes
    marginalized subtracts two of them that nearly cancel, bound 2e-4, and
    5e-4 with the bright neighbour's shape among them.

    The two sources overlap by less than half. Where two templates are nearly
    the same (0.3% of the fluxes of a real tile), the solve amplifies the
    rounding with the variance it returns.
    """
    for seed in range(4):
        psfs, scenes = _tractor_scenes(seed, brighter=brighter)
        theta = _fit_scenes("cpu", psfs, scenes, sky=sky)["theta"]
        a, b = (_fit_scenes(e, psfs, {**scenes, "theta0": theta}, n_iter=0,
                            sky=sky) for e in pair)
        np.testing.assert_array_equal(a["theta"], b["theta"])
        shift = 100 * EPS32 * np.maximum(
            a["flux"] * a["flux_ivar"] ** 0.5,
            brighter * NEIGHBOUR * a["flux_ivar_iso"] ** 0.5
            * scenes["active"][:, 1:])
        for flux, err in (
            ("flux", a["flux_ivar"] ** -0.5),
            ("psf_flux", a["psf_flux_ivar"] ** -0.5),
            ("sw_flux", a["sw_var"] ** 0.5),
            ("gaap", a["gaap_err"]),
            ("skysig", 1.0),
        ):
            _within(f"{flux}, in its error", (b[flux] - a[flux]) / err, shift)
        for name, bound in (
            ("flux_ivar", 1e-5), ("flux_ivar_iso", 1e-5),
            ("psf_flux_ivar", 1e-5), ("gaap_err", 1e-5), ("sw_var", 1e-5),
            ("flux_var_tot", 2e-4 if brighter == 1 else 5e-4),
            ("chi2b", 20 * EPS32 + 2 * shift / a["chi2b"] ** 0.5),
            ("psf_chi2", 20 * EPS32 + 2 * shift / a["psf_chi2"] ** 0.5),
        ):
            _within(f"{name}, relative", b[name] / a[name] - 1, bound)
        if brighter == 1:
            for name in ("rchisq", "fracflux", "fracmasked"):
                _within(name, b[name] - a[name], 1e-5)


@pytest.mark.parametrize("sky", [False, True])
@pairs("cpu", "gpu")
def test_tractor_fits_reach_the_same_minimum(pair, sky):
    """Fits from one start, scored where each stops.

    A fit takes one more step once a full step would gain less than 0.1 in the
    objective, which leaves it within 0.005 of the minimum: twenty of the last
    digits of a float32 number near 3000. In units of the parameters' covariance
    the objective is the squared distance from the minimum, so two fits stop
    within ``2 sqrt(0.005) = 0.14`` of each other, all the parameters taken
    together.
    """
    most = np.sqrt(20 * np.spacing(np.float32(3000))) * 2
    for seed in range(4):
        psfs, scenes = _tractor_scenes(seed)
        a, b = (_fit_scenes(e, psfs, scenes, sky=sky) for e in pair)
        for i in range(len(scenes["active"])):
            at_a, hessian = _objective(psfs, scenes, i, a["theta"][i], sky)
            at_b, _ = _objective(psfs, scenes, i, b["theta"][i], sky)
            step = (b["theta"][i] - a["theta"][i]).ravel().astype(float)
            _within("parameters, in their errors",
                    np.sqrt(step @ hessian @ step), most)
            _within("objective", at_b - at_a, (most / 2) ** 2)
        _within("flux, in its error",
                (b["flux"] - a["flux"]) / a["flux_var_tot"] ** 0.5, most)
        # The prior's width is the most an ellipticity's error can be.
        _within("ellipticity", b["theta"][:, 0, 4:] - a["theta"][:, 0, 4:],
                most * PRIOR_SIG[4])


@pairs("cpu", "gpu")
def test_tractor_fits_beside_a_bright_star(pair):
    """Galaxies next to a source of S/N 3e4: most fits agree, a few do not.

    chi2 is then dominated by how well the star is modeled, and its last float32
    digits hide the last steps of the galaxies.
    """
    shift = []
    for seed in range(30):
        psfs, scenes = _tractor_scenes(seed, brighter=1000)
        a, b = (_fit_scenes(e, psfs, scenes) for e in pair)
        shift.extend(np.abs(
            (b["flux"] - a["flux"]) / a["flux_var_tot"] ** 0.5).max(1))
    print(f"flux, in its error: median {np.median(shift):.2g}, largest"
          f" {np.max(shift):.2g}; {np.mean(np.array(shift) > 0.14):.1%} above 0.14")
    assert np.median(shift) < 0.1
    assert np.mean(np.array(shift) > 0.14) < 0.2


@pairs("cpu", "gpu")
def test_tractor_on_a_tile(pair, monkeypatch):
    """The tile's stamps, scenes and PSF spectra, before any step of the fit.

    Bounds as at the same parameters. The PSF spectra, of peak 1, come from
    one float32 transform: 4 ``EPS32``, doubled for the PSF's own
    normalization, made on the device that uses them.
    """
    rng = np.random.default_rng(77)
    n_bands, size = 3, 192
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.0, 2.6)])
    img = rng.normal(size=(n_bands, size, size)).astype(np.float32)
    x = np.array([40.2, 88.6, 95.1, 150.3])
    y = np.array([64.1, 64.3, 66.0, 120.7])
    for xi, yi, flux in zip(x, y, (400.0, 600.0, 300.0, 150.0)):
        ix, iy = int(round(xi)) - 10, int(round(yi)) - 10
        img[:, iy:iy + 21, ix:ix + 21] += flux * psfs

    def stage(name):
        transform, spectra = jax_backend.precompute_psf_k, []

        def precompute_psf_k(*args):
            spectra.append(transform(*args))
            return spectra[-1]

        with monkeypatch.context() as patch:
            patch.setattr(jax_backend, "precompute_psf_k", precompute_psf_k)
            raw, _, label = fit_tile_arrays(
                img, np.ones_like(img), psfs[None], np.zeros(4, dtype=np.int64),
                x, y, np.full(4, 21.5), np.full(4, 2.5), fr_star=1.8,
                noise_corr=np.ones(n_bands, dtype=np.float32), backend=name,
                n_iter=0)
        assert label == f"jax_{name}"
        assert all(s.devices() == {_device(name)} for s in spectra)
        return raw, [np.asarray(s) for s in spectra]

    (a, spectra_a), (b, spectra_b) = (stage(name) for name in pair)
    for one, other in zip(spectra_a, spectra_b, strict=True):
        _within("PSF spectra, of peak", np.abs(other - one), 8 * EPS32)
    assert a["ok"].all()
    np.testing.assert_array_equal(b["ok"], a["ok"])
    np.testing.assert_array_equal(b["flags"], a["flags"])
    for flux, err in (("flux", "ferr"), ("psf_flux", "psf_ferr"),
                      ("gaap", "gaap_err"), ("sw", "sw_err")):
        _within(f"{flux}, in its error", (b[flux] - a[flux]) / a[err], 1e-3)
        _within(f"{err}, relative", b[err] / a[err] - 1, 1e-5)
    _within("ferr_tot, relative", b["ferr_tot"] / a["ferr_tot"] - 1, 1e-4)


# --------------------------------------------------------------------------- #
# frostz photometric redshifts
# --------------------------------------------------------------------------- #

def noisy_galaxies(bundle, n=400, seed=3):
    """Six-band fluxes of a bundle's templates at S/N 2 to 100, some missing."""
    rng = np.random.default_rng(seed)
    flux = bundle.flux[rng.integers(0, len(bundle.flux), n)].astype(float)
    flux *= 10 ** rng.uniform(0, 2, n)[:, None] / flux[:, 2:3]
    err = (flux[:, 2:3] / 10 ** rng.uniform(0.3, 2.0, n)[:, None]
           * [1.5, 0.8, 1.0, 1.2, 2.0, 2.5])
    flux += rng.normal(size=flux.shape) * err
    return dict(flux=flux, err=err, ok=rng.random(flux.shape) > 0.05,
                mag=np.clip(23.9 - 2.5 * np.log10(np.maximum(flux[:, 2], 0.3)),
                            17, 26))


def check_frostz(bundle, galaxies, a, b, seed=0):
    """Assert that two engines' columns differ by the rounding of one posterior.

    ln L is a float32 difference of terms as large as the galaxy's
    ``sum(S/N^2)``, so it rounds by a few ``EPS32`` of that, and the
    cumulative posterior sums ``nz`` cells: a probability is good to
    ``delta = 2 EPS32 (sum(S/N^2) + nz)``. Every other bound follows:

    * a redshift that is a quantile q of the posterior lies between its
      quantiles ``q - delta`` and ``q + delta``, a wide interval where the
      posterior has a gap at q;
    * ODDS, a probability around the highest cell, is good to ``delta``,
      except where the two highest cells tie to ``delta`` and either may win;
    * B_LN and V_DCR, posterior means, move by ``delta`` times the posterior's
      own scatter, and round as float32 numbers.
    """
    rows = np.flatnonzero(a["CHROM_VALID"])
    np.testing.assert_array_equal(b["CHROM_VALID"], a["CHROM_VALID"])
    g = {k: v[rows] for k, v in galaxies.items()}
    n, nz = len(rows), bundle.nz
    snr2 = bundle._prep_photometry(g["flux"], g["err"], g["ok"])[2].astype(float)
    ln_post = (bundle.ln_likelihood(g["flux"], g["err"], g["ok"])
               + bundle.ln_prior(g["mag"]).reshape(n, -1)).astype(float)
    post = np.exp(ln_post - ln_post.max(1, keepdims=True)).reshape(n, nz, -1)
    post *= bundle.z_weight[:, None]
    post /= post.sum((1, 2), keepdims=True)
    p_z = post.sum(2)
    cdf = np.cumsum(p_z, 1) - 0.5 * p_z
    delta = 2 * EPS32 * (snr2 + nz)

    def width(q):
        q = np.broadcast_to(q, n)
        lo, hi = (np.array([np.interp(p, c, bundle.z_grid)
                            for p, c in zip(q + s * delta, cdf)])
                  for s in (-1, 1))
        return hi - lo + 4 * EPS32 * hi

    def difference(name):
        return b[name][rows].astype(float) - a[name][rows]

    draw = np.random.default_rng(seed).random(len(galaxies["mag"]))[rows]
    for name, bound in (
        ("Z_PHOT", width(0.5)), ("Z_MC", width(draw)),
        ("Z_SIGMA", 0.5 * (width(0.16) + width(0.84))),
    ):
        _within(name, difference(name), bound)
        print(f"  {name}, in Z_SIGMA: largest difference"
              f" {np.max(np.abs(difference(name)) / a['Z_SIGMA'][rows]):.2g}")
    density = np.sort(p_z / bundle.z_weight, axis=1)
    tied = density[:, -2] > (1 - 2 * delta) * density[:, -1]
    print(f"  {tied.sum()} of {n} galaxies have two highest cells")
    assert tied.mean() < 0.05
    _within("ODDS", difference("ODDS")[~tied], delta[~tied])
    _within("CHI2_MIN", difference("CHI2_MIN"), 2 * delta)
    for name, values in (("B_LN", bundle.b_ln), ("V_DCR", bundle.v_dcr)):
        flat = post.reshape(n, -1)
        mean = flat @ values
        scatter = np.sqrt(np.maximum(flat @ values.astype(float) ** 2
                                     - mean ** 2, 0))
        _within(name, difference(name),
                delta * scatter + 4 * EPS32 * np.abs(values).max())


@pairs("numba", "cpu", "gpu")
def test_frostz(pair, monkeypatch, bundle_path):  # noqa: F811
    """Noisy galaxies: bounds in :func:`check_frostz`."""
    bundle = FrostzBundle(bundle_path)
    galaxies = noisy_galaxies(bundle)
    engine = FrostzBundle._fit_rows_jax

    def stage(name):
        if name == "numba":
            return bundle.fit(backend="numba", **galaxies)
        monkeypatch.setattr(
            FrostzBundle, "_fit_rows_jax",
            lambda self, *args, platform: engine(self, *args, platform=name))
        return bundle.fit(backend="jax", **galaxies)

    check_frostz(bundle, galaxies, *(stage(name) for name in pair))


# --------------------------------------------------------------------------- #
# ngmix metacalibration
# --------------------------------------------------------------------------- #

def _same_fits(a, b):
    """Two lists of fit dicts: the same flags and steps, and the same values.

    Everything is float64. The engines take the same number of steps from the
    same start, so where each stops does not enter, and only rounding is
    left: 2e-16 of a parameter, 1e-13 of its error at S/N 250, amplified by
    the metacalibration's transforms and the fit's solves. Bound 1e-9 of the
    error, and of the errors themselves.
    """
    assert len(a) == len(b)
    for one, other in zip(a, b):
        assert one["flags"] == other["flags"] == 0
        assert one["nfev"] == other["nfev"]
    pars, cov, s2n = (np.array([[fit[key] for fit in fits] for fits in zip(a, b)])
                      for key in ("pars", "pars_cov", "s2n"))
    err = np.sqrt(np.diagonal(cov, axis1=-2, axis2=-1))
    _within("fit parameters, in their errors",
            (pars[:, 1] - pars[:, 0]) / err[:, 0], 1e-9)
    _within("fit errors, relative", err[:, 1] / err[:, 0] - 1, 1e-9)
    _within("S/N, relative", s2n[:, 1] / s2n[:, 0] - 1, 1e-9)
    print(f"  ellipticity: largest difference"
          f" {np.abs(pars[:, 1, 2:4] - pars[:, 0, 2:4]).max():.2g},"
          f" S/N {s2n.min():.0f} to {s2n.max():.0f}")


def _same_psf(a, b):
    """PSF columns, float64 averages over the epochs [1, arcsec^2]: to 1e-12."""
    for key in ("g_psf", "g_psf_err", "T_psf", "T_psf_err"):
        _within(key, np.subtract(b[key], a[key]), 1e-12)


@contextlib.contextmanager
def _ngmix_server():
    """The server that fits every ngmix process's objects, in batches of 4 on
    JAX's default device, its loops in this process."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "s")
        server = Server(path, os.path.join(tmp, "stats"), 4)
        with Listener(path, family="AF_UNIX") as listener:
            for target, args in ((server.accept, (listener,)),
                                 (server.device_loop, ()),
                                 (server.result_loop, ())):
                threading.Thread(target=target, args=args, daemon=True).start()
            with pytest.MonkeyPatch.context() as patch:
                patch.setenv("SP_NGMIX_SERVER", path)
                yield server


def _from_two_processes(fit, objects):
    """``fit`` of the first five ``objects`` and of the rest, sent at once by
    two feeders, as two ngmix processes do."""
    parts, out = (objects[:5], objects[5:]), [None, None]

    def feed(i):
        out[i] = fit(parts[i])

    feeders = [threading.Thread(target=feed, args=(i,)) for i in (0, 1)]
    for feeder in feeders:
        feeder.start()
    for feeder in feeders:
        feeder.join()
    return out[0] + out[1]


@functools.cache
def _fits_on_the_tile_detections(engine, metacal_noise):
    # Seven epochs are padded to eight; two and three are not padded.
    jobs = [metacal_cases._job(seed, (0.02, -0.01), n_epoch, noise, (0.08, 0.03))
            for seed, (n_epoch, noise) in enumerate(zip(
                (2, 3, 2, 3, 7, 3, 2, 3), (3.0, 10.0, 10.0, 3.0) * 2))]

    def fit(jobs):
        return make_backend(
            "numba" if engine == "numba" else "jax", centroid_source="hsm",
            metacal_noise=metacal_noise, metacal_psf="fitgauss").fit(jobs)

    if engine == "numba":
        return fit(jobs)
    if engine == "server":
        with _ngmix_server() as server:
            fits = _from_two_processes(fit, jobs)
            assert server.stats["clients"] == 2
            assert server.stats["objects"] == len(jobs)
        return fits
    with jax.default_device(_device(engine)):
        return fit(jobs)


@pytest.mark.parametrize("metacal_noise", ["fusion", "fixnoise"])
@pairs("numba", "cpu", "gpu")
def test_ngmix_on_the_tile_detections(pair, metacal_noise):
    """Galaxies of two to seven epochs at S/N 10 to 90 behind an elliptical PSF,
    metacalibrated and fitted."""
    a, b = (_fits_on_the_tile_detections(e, metacal_noise) for e in pair)
    _same_fits(*([r.resdict[t] for r in results for t in METACAL_TYPES]
                 for results in (a, b)))
    for one, other in zip(a, b):
        _same_psf(one.orig, other.orig)
        _same_psf(one.reconv, other.reconv)


@pytest.fixture(scope="module")
def field(tmp_path_factory):
    """Exposures of galaxies alone, in a pair and on a border between patches;
    a cosmic ray crosses one of them on the first exposure."""
    return per_image_cases.draw(
        tmp_path_factory.mktemp("field") / "exp", per_image_cases.FIELD, ray=2)


@functools.cache
def _rows_detected_on_each_image(engine, field, with_z=False):
    """Each image's catalogue of the module run on two patches."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(per_image_cases.ex, "evaluate_galaxy_psf",
                      per_image_cases.drawn_psf)
        z_path = None
        if with_z:
            wcs = per_image_cases._wcs(1)
            z_psf = galsim.Moffat(beta=3.0, fwhm=0.55).shear(g1=-0.05, g2=0.0)

            class ZBand:
                offset = type("", (), dict(dra_arcsec=0.0, ddec_arcsec=0.0, n_matched=0))

                def __init__(self, path, cat_path, ra, dec):
                    pass

                def stamps(self, ra, dec, noise):
                    for a, d, (x, y) in zip(ra, dec, per_image_cases.GRID.plane(ra, dec)):
                        if y > per_image_cases.CELL / 2 + 5:
                            yield None
                            continue
                        pix = wcs.all_world2pix([[a, d]], 0)[0]
                        offset = (pix - np.round(pix))[::-1]
                        local = per_image_cases.sp.get_galsim_jacobian(wcs, a, d)
                        draw = dict(wcs=local, offset=tuple(offset[::-1]))
                        image = galsim.ImageD(51, 51)
                        for gx, gy, flux, hlr, g1, g2 in per_image_cases.FIELD:
                            if np.hypot(gx - x, gy - y) < 12:
                                gal = galsim.Exponential(half_light_radius=hlr, flux=2 * flux)
                                gal = gal.shear(g1=g1, g2=g2).shift(gx - x, gy - y)
                                galsim.Convolve(gal, z_psf).drawImage(
                                    image, add_to_image=True, **draw
                                )
                        units = noise(*np.round(pix).astype(int)[::-1])
                        yield dict(
                            gal=image.array, weight=np.ones((51, 51)),
                            flag=np.zeros((51, 51), dtype=np.int32),
                            psf=z_psf.drawImage(nx=51, ny=51, **draw).array,
                            wcs=local, offset=offset, psf_offset=offset,
                            unit_noise=units,
                            psf_wrong=np.zeros((51, 51), dtype=bool),
                        )

            patch.setattr(per_image_cases.sp, "HscZBand", ZBand)
            z_path = str(field / "wcs.sqlite")
        run = functools.partial(
            per_image_cases.run, field, [(0.0, 3.0), (9.0, -8.0)], z=z_path
        )
        if engine == "numba":
            return run()
        with (_ngmix_server() if engine == "server"
              else jax.default_device(_device(engine))):
            return run(backend="jax")


def _same_rows(a, b, with_z=False):
    """The rows detected on each image, their fits, and the PSF columns.

    Patches are searched in float32, so a row's center [arcsec] carries a
    rounding error of ``EPS32``. The galaxy's stamp and its PSFs are cut there
    and fitted in float64: the PSF columns [1, arcsec^2] move by as much, and
    the fits by less than 1e-5 of their errors.
    """
    for t in METACAL_TYPES:
        one, other = a[t], b[t]
        assert np.sum(one["detected"]) >= len(per_image_cases.FIELD), t
        for key in one.dtype.names:
            if one[key].dtype.kind != "f":
                assert np.array_equal(one[key], other[key]), (t, key)
        on = one["detected"] == 1
        one, other = one[on], other[on]
        assert np.all(one["flags"] == 0), t
        for key in ("ra", "dec", "ra_stamp", "dec_stamp"):
            _within(f"{t} {key} [arcsec]", (other[key] - one[key]) * 3600, EPS32)
        # Joint fits add a bright z band (higher S/N, smaller error), so the
        # float32 detection shift (EPS32) in ra_stamp moves g1/err ~2x further.
        fit_bound = 3e-5 if with_z else 1e-5
        for key in ("g1", "g2", "T", "flux"):
            err = one[f"{key}_err"]
            _within(f"{t} {key}, in its error", (other[key] - one[key]) / err, fit_bound)
            _within(f"{t} {key}_err, relative", other[f"{key}_err"] / err - 1, 1e-6)
        for key in ("s2n", "det_nu"):
            _within(f"{t} {key}, relative", other[key] / one[key] - 1, 1e-6)
        for key in ("g1_psf_orig", "g2_psf_orig", "T_psf_orig", "T_psf_reconv"):
            _within(f"{t} {key}", other[key] - one[key], EPS32)
        if with_z:
            joint = one["hsc_z"] == 1
            assert joint.any() and not joint.all(), t
            _within(
                f"{t} flux_z, in its error",
                (other["flux_z"][joint] - one["flux_z"][joint]) / one["flux_err_z"][joint],
                fit_bound,
            )
            _within(
                f"{t} flux_err_z, relative",
                other["flux_err_z"][joint] / one["flux_err_z"][joint] - 1,
                1e-6,
            )
            _within(
                f"{t} s2n_r, relative",
                other["s2n_r"] / one["s2n_r"] - 1,
                1e-6,
            )
            assert np.isnan(other["flux_z"][~joint]).all(), t
            assert np.isnan(other["flux_err_z"][~joint]).all(), t
            for key in ("g1_psf_orig_z", "g2_psf_orig_z", "T_psf_orig_z", "T_psf_reconv_z"):
                _within(f"{t} {key}", other[key][joint] - one[key][joint], EPS32)
                assert np.isnan(other[key][~joint]).all(), (t, key)


@functools.cache
def _fits_joint_r_and_z(engine):
    """Simulated stamps with and without HSC z fitted on tile detections."""
    jobs = []
    # Elliptical PSFs avoid the exact-zero quadrupole cancellation where
    # sqrt(max(0, 0 ± eps)) amplifies float64 rounding to ~1e-8 on 1p/1m.
    r_psf = galsim.Moffat(beta=3.0, fwhm=0.7).shear(g1=0.06, g2=-0.03)
    z_psf = galsim.Moffat(beta=3.0, fwhm=0.6).shear(g1=-0.04, g2=0.02)
    gal = galsim.Exponential(half_light_radius=0.5).shear(g1=0.1, g2=-0.05)
    for seed in range(4):
        stamp, z = hsc_z_cases._stamp_and_z(seed=seed + 10)
        rng_d = np.random.RandomState(seed + 100)
        for k, wcs in enumerate(stamp.jacobs):
            clean = galsim.Convolve(gal, r_psf).drawImage(nx=51, ny=51, wcs=wcs).array
            sigma = np.sqrt((clean ** 2).sum()) / 20
            stamp.gals[k] = clean + rng_d.normal(0, sigma, (51, 51))
            stamp.weights[k] = np.full((51, 51), sigma ** -2)
            stamp.psfs[k] = r_psf.drawImage(nx=51, ny=51, wcs=wcs).array
        zclean = galsim.Convolve(gal, z_psf).drawImage(nx=51, ny=51, wcs=z["wcs"]).array
        zsigma = np.sqrt((zclean ** 2).sum()) / 20
        z["gal"] = zclean + rng_d.normal(0, zsigma, (51, 51))
        z["weight"] = np.full((51, 51), zsigma ** -2)
        z["psf"] = z_psf.drawImage(nx=51, ny=51, wcs=z["wcs"]).array
        if seed % 2 == 0:
            stamp.z = z
        prior, rng = per_image_cases.sp.object_prior(stamp)
        jobs.append(per_image_cases.sp.ObjectJob(seed + 1, seed, stamp, prior, rng))

    def fit(batch):
        return make_backend(
            "numba" if engine == "numba" else "jax",
            metacal_psf="fitgauss", metacal_noise="fusion",
            weight_source="exposure_weight", blend_handling="noisefill",
        ).fit(batch)

    if engine == "numba":
        return fit(jobs), [j.stamp.z_psf for j in jobs]
    if engine == "server":
        with _ngmix_server() as server:
            fits = _from_two_processes(fit, jobs)
            assert server.stats["objects"] == len(jobs)
        return fits, [j.stamp.z_psf for j in jobs]
    with jax.default_device(_device(engine)):
        return fit(jobs), [j.stamp.z_psf for j in jobs]


@pairs("numba", "cpu", "gpu")
def test_ngmix_joint_r_and_z(pair):
    """Simulated stamps with and without HSC z agree across numba, JAX CPU and JAX GPU."""
    (a, z_a), (b, z_b) = (_fits_joint_r_and_z(e) for e in pair)
    for one, other, za, zb in zip(a, b, z_a, z_b):
        _same_fits(
            [one.resdict[t] for t in METACAL_TYPES],
            [other.resdict[t] for t in METACAL_TYPES],
        )
        for t in METACAL_TYPES:
            assert one.resdict[t]["hsc_z"] == other.resdict[t]["hsc_z"]
            if one.resdict[t]["hsc_z"]:
                _within(
                    f"{t} s2n_r, relative",
                    other.resdict[t]["s2n_r"] / one.resdict[t]["s2n_r"] - 1,
                    1e-9,
                )
        _same_psf(one.orig, other.orig)
        _same_psf(one.reconv, other.reconv)
        if za is None:
            assert zb is None
        else:
            _same_psf(za["orig"], zb["orig"])
            _same_psf(za["reconv"], zb["reconv"])


def test_ngmix_through_its_server(field):
    """The path a job with GPUs takes: one server cuts the objects of several
    ngmix processes into its own batches. Each object's numbers are those of
    a direct fit, on whichever device JAX uses by default."""
    device = jax.devices()[0].platform
    a, b = (_fits_on_the_tile_detections(e, "fusion") for e in (device, "server"))
    _same_fits(*([r.resdict[t] for r in results for t in METACAL_TYPES]
                 for results in (a, b)))
    for with_z in (False, True):
        a, b = (_rows_detected_on_each_image(e, field, with_z=with_z) for e in (device, "server"))
        _same_rows(a, b, with_z=with_z)


@pytest.mark.parametrize("with_z", [False, True])
@pairs("numba", "cpu", "gpu")
def test_ngmix_detecting_on_each_image(pair, field, with_z):
    """Rows detected on each metacalibrated image: the same rows and fits,
    with and without HSC z.

    A row's outline is a set of pixels above a threshold in units of the
    noise, so it is identical unless a pixel lies within rounding, ``EPS32``,
    of the threshold.
    """
    _same_rows(
        *(_rows_detected_on_each_image(engine, field, with_z=with_z) for engine in pair),
        with_z=with_z,
    )
