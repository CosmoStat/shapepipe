"""Every JAX engine gives the same numbers on a CPU and on a GPU.

One case per stage with a JAX path, each running the stage's own engine on
the same input on JAX's CPU device and on its GPU. Where JAX sees no GPU the
cases are skipped. Tolerances, each far below the measurement's noise:

* pixel PSF fit (float64): model stamps to 1e-6 of the stamp's peak;
* PSF-matched detection image (float32 FFTs): 1e-5 of its largest value;
* Tractor (float32 stamps, float64 solves): fluxes to 1% of their error,
  shapes to 1e-3;
* frostz (float32): redshifts to 1e-3, spectral moments to 1e-5;
* ngmix metacal, on the tile's detections and per image (float64): shapes to
  1e-7, sizes to 1e-6, the same detections and flags.
"""

import functools

import galsim  # noqa: F401 - loaded before jax, as the runners do
import jax
import numpy as np
import pytest

from shapepipe.modules.frostz_package.frostz import FrostzBundle
from shapepipe.modules.ngmix_package import per_image_detection as pid
from shapepipe.modules.ngmix_package.batches import obs_arrays
from shapepipe.modules.ngmix_package.ngmix import METACAL_TYPES, make_backend
from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from shapepipe.modules.tractor_package import fit_tile_arrays
from tests.module import test_ngmix_jax_backend as metacal_cases
from tests.module import test_ngmix_per_image as per_image_cases
from tests.module.test_frostz import (  # noqa: F401 - fixtures
    bundle_path,
    galaxies,
)
from tests.module.test_stack5_standalone import _write_synthetic_star_ldac
from tests.module.test_tractor import _gaussian_psf


pytestmark = pytest.mark.usefixtures("small_jax_batches")


@pytest.fixture(autouse=True)
def _needs_a_gpu():
    try:
        jax.devices("gpu")
    except RuntimeError:
        pytest.skip("JAX sees no GPU")


def _on_both(stage):
    return stage("cpu"), stage("gpu")


def test_pixel_psf_fit(tmp_path):
    from astropy.io import fits

    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )

    rng = np.random.default_rng(7)
    paths = {90: [], 10: []}
    for ccd in (5, 22):
        for percent, n_stars in ((90, 32), (10, 8)):
            path = tmp_path / f"star_split_ratio_{percent}-2236653-{ccd}.fits"
            _write_synthetic_star_ldac(path, ccd, rng, n_stars=n_stars)
            paths[percent].append(str(path))

    def stage(platform):
        out = tmp_path / platform
        summary = run_standalone_rung2_exposure(
            train_paths=paths[90], reserve_paths=paths[10],
            out_psf_dir=str(out), prior_mode="stack5", backend=platform,
        )
        assert summary["backend"] == platform
        return {
            f.name: fits.getdata(f, "PSF_DATA")["PSF_MASK"][0]
            for f in sorted(out.glob("*.psf"))
        }

    cpu, gpu = _on_both(stage)
    assert len(cpu) == 2 and cpu.keys() == gpu.keys()
    for name in cpu:
        np.testing.assert_allclose(
            gpu[name], cpu[name], rtol=0, atol=1e-6 * np.abs(cpu[name]).max())


def test_detection_image(monkeypatch):
    rng = np.random.default_rng(11)
    img = rng.normal(size=(256, 256)).astype(np.float32)
    yy, xx = np.mgrid[-7:8, -7:8]
    x, y = (a.ravel() for a in np.meshgrid([32.0, 128.0, 224.0],
                                           [32.0, 128.0, 224.0]))
    grid = {
        "psf": np.array([np.exp(-0.5 * ((xx / (1.5 + a / 900)) ** 2
                                        + (yy / (1.5 + b / 900)) ** 2))
                         for a, b in zip(x, y)]),
        "x": x, "y": y, "n_exp": np.ones(9, dtype=int),
    }
    engine = dk._detection_image_jax

    def stage(platform):
        monkeypatch.setattr(dk, "_detection_image_jax",
                            functools.partial(engine, platform=platform))
        return dk.detection_image(img, np.ones_like(img), grid, 15,
                                  backend="gpu")

    cpu, gpu = _on_both(stage)
    np.testing.assert_allclose(gpu, cpu, rtol=0, atol=1e-5 * np.abs(cpu).max())


def test_tractor():
    rng = np.random.default_rng(77)
    n_bands, size = 3, 192
    psfs = np.stack([_gaussian_psf(21, s) for s in (1.8, 2.0, 2.6)])
    img = rng.normal(size=(n_bands, size, size)).astype(np.float32)
    x = np.array([40.2, 88.6, 95.1, 150.3])
    y = np.array([64.1, 64.3, 66.0, 120.7])
    for xi, yi, flux in zip(x, y, (400.0, 600.0, 300.0, 150.0)):
        ix, iy = int(round(xi)) - 10, int(round(yi)) - 10
        img[:, iy:iy + 21, ix:ix + 21] += flux * psfs

    def stage(platform):
        raw, _, engine = fit_tile_arrays(
            img, np.ones_like(img), psfs[None], np.zeros(4, dtype=np.int64),
            x, y, np.full(4, 21.5), np.full(4, 2.5), fr_star=1.8,
            noise_corr=np.ones(n_bands, dtype=np.float32), backend=platform,
        )
        assert engine == f"jax_{platform}"
        return raw

    cpu, gpu = _on_both(stage)
    assert cpu["ok"].all()
    np.testing.assert_array_equal(gpu["ok"], cpu["ok"])
    for flux, err in (("flux", "ferr"), ("gaap", "gaap_err"), ("sw", "sw_err")):
        assert np.max(np.abs(gpu[flux] - cpu[flux]) / cpu[err]) < 1e-2, flux
    for name in ("re_arcsec", "g1", "g2"):
        np.testing.assert_allclose(gpu[name], cpu[name], rtol=0, atol=1e-3)


def test_frostz(monkeypatch, bundle_path, galaxies):  # noqa: F811
    engine = FrostzBundle._fit_rows_jax

    def stage(platform):
        monkeypatch.setattr(
            FrostzBundle, "_fit_rows_jax",
            lambda self, *a, platform=None, _on=platform: engine(
                self, *a, platform=_on))
        return FrostzBundle(bundle_path).fit(
            backend="jax", **{k: galaxies[k] for k in ("flux", "err", "ok", "mag")})

    cpu, gpu = _on_both(stage)
    np.testing.assert_array_equal(gpu["CHROM_VALID"], cpu["CHROM_VALID"])
    for name, atol in (("Z_PHOT", 1e-3), ("Z_MC", 1e-3), ("Z_SIGMA", 1e-3),
                       ("ODDS", 1e-3), ("B_LN", 1e-5), ("V_DCR", 1e-5)):
        np.testing.assert_allclose(gpu[name], cpu[name], rtol=0, atol=atol)


def _same_fit(gpu, cpu):
    assert gpu["flags"] == cpu["flags"]
    np.testing.assert_allclose(gpu["g"], cpu["g"], rtol=0, atol=1e-7)
    np.testing.assert_allclose(gpu["T"], cpu["T"], rtol=1e-6, atol=1e-7)


ENGINE = dict(centroid_source="hsm", metacal_noise="fusion",
              metacal_psf="fitgauss")


def test_ngmix_on_the_tile_detections():
    def stage(platform):
        with jax.default_device(jax.devices(platform)[0]):
            return make_backend("jax", **ENGINE).fit(
                [metacal_cases._job(s, (0.02, -0.01), n)
                 for s, n in ((1, 3), (2, 2), (3, 5))])

    for cpu, gpu in zip(*_on_both(stage)):
        for name in METACAL_TYPES:
            _same_fit(gpu.resdict[name], cpu.resdict[name])


def test_ngmix_detecting_on_each_image():
    obs = [per_image_cases.scene(per_image_cases.PAIR, seed=s) for s in (4, 11)]

    def stage(platform):
        with jax.default_device(jax.devices(platform)[0]):
            return make_backend("jax", per_image=True, **ENGINE)._fit_per_image(
                [pid.Candidate() for _ in obs], [obs_arrays(o) for o in obs],
                [pid.flagged_pixels(o) for o in obs],
                [per_image_cases.PRIOR.cen_prior.sigma1] * len(obs))

    for cpu, gpu in zip(*_on_both(stage)):
        assert len(gpu.rows) == len(cpu.rows) == 2
        for row_gpu, row_cpu in zip(gpu.rows, cpu.rows):
            for name in METACAL_TYPES:
                assert row_gpu[name]["detected"] and row_cpu[name]["detected"]
                _same_fit(row_gpu[name], row_cpu[name])
