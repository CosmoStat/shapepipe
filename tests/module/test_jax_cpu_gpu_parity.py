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

import functools

import galsim  # noqa: F401 - loaded before jax, as the runners do
import jax
import numpy as np
import pytest

from shapepipe.modules.jax_psf_package import gp_kernel, pipeline
from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from tests.module.test_stack5_standalone import _write_synthetic_star_ldac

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

    float32 Fourier transforms of one cell at a time. A transform of N pixels
    rounds each output by about ``EPS32 sqrt(log2 N)``, 4 ``EPS32`` here, of
    the cell's largest value; there is one forward and one back. So 8
    ``EPS32`` of the cell's largest value: 0.02 of the noise in the star's
    cell, and 1e-5 of it elsewhere.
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
    img[83:98, 73:88] += 2e4 * noise * psf[4] / (psf[4] ** 2).sum()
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
    largest = np.empty_like(a)
    for r0, r1 in spans[0]:
        for c0, c1 in spans[1]:
            largest[r0:r1, c0:c1] = np.abs(a[r0:r1, c0:c1]).max()
    _within("filtered image, in its noise", (b - a) / noise,
            8 * EPS32 * largest / noise)
