"""Unit tests for the counter-stretched SExtractor filter."""

from pathlib import Path

import galsim
import numpy as np
import pytest
from scipy.signal import fftconvolve

from shapepipe.modules.psfex_interp_package import counter_filter as cf
from shapepipe.modules.psfex_interp_package import detect_kernel as dk
from tests.module.test_detect_kernel import _make_wcs, _write_psf

REPO = Path(__file__).resolve().parents[2]


def _moffat_stamp(fwhm, g1, g2, beta=3.5, size=25):
    psf = galsim.Moffat(beta=beta, fwhm=fwhm).shear(g1=g1, g2=g2)
    img = psf.drawImage(nx=size, ny=size, scale=1.0)
    arr = img.array.astype(np.float64)
    return arr / arr.sum()


def _committed_gauss_l2():
    conv = REPO / "workflow" / "config" / "cfis" / "gauss_3.0_7x7.conv"
    rows = [
        ln for ln in conv.read_text().splitlines()
        if ln.strip() and not ln.startswith(("#", "CONV"))
    ]
    mat = np.loadtxt(rows, dtype=np.float64)
    mat /= mat.sum()
    return float(np.sqrt(np.sum(mat * mat)))


def test_round_psf_gives_round_filter():
    psf = _moffat_stamp(4.0, 0.0, 0.0)
    ker, info = cf.counter_kernel(psf, size=15)
    assert ker.shape == (15, 15)
    assert np.isclose(ker.sum(), 1.0, atol=1e-12)
    assert abs(info["g1"]) < 1e-4
    assert abs(info["g2"]) < 1e-4
    assert info["residual_g"] < 1e-4


@pytest.mark.parametrize(
    "fwhm,g1,g2",
    [
        (3.5, 0.04, 0.00),
        (4.2, -0.05, 0.04),
        (5.0, 0.03, -0.06),
        (5.5, -0.07, -0.03),
    ],
)
def test_counter_kernel_rounds_convolved_moffat_and_preserves_noise_norm(fwhm, g1, g2):
    ref_l2 = _committed_gauss_l2()
    psf = _moffat_stamp(fwhm, g1, g2)
    ker, info = cf.counter_kernel(psf, size=15)
    conv = fftconvolve(psf, ker, mode="full")
    cg1, cg2, _ = cf.measure_hsm(conv)
    assert np.hypot(cg1, cg2) < 2e-4
    # Kernel must be stretched opposite to PSF.
    assert info["g1"] * g1 + info["g2"] * g2 < 0
    # L2 noise norm matches committed gauss_3.0_7x7.conv within 2.5%.
    assert np.isclose(info["l2_norm"], ref_l2, rtol=0.025)


def test_fallback_when_no_psf():
    ker, info = cf.counter_kernel(None, size=15)
    assert info["fallback"] is True
    assert np.isclose(ker.sum(), 1.0, atol=1e-12)
    assert abs(info["g1"]) < 1e-4 and abs(info["g2"]) < 1e-4


def test_tile_mean_psf_uses_coadd_psf_grid_and_gates(tmp_path):
    w = _make_wcs()
    basis = np.zeros((6, 25, 25))
    basis[0] = _moffat_stamp(4.0, 0.05, -0.03, size=25)
    p_good = tmp_path / "good.psf"
    p_bad = tmp_path / "bad.psf"
    _write_psf(p_good, basis, n_acc=40, chi2=1.0)
    _write_psf(p_bad, basis, n_acc=40, chi2=5.0)
    ccds = [
        dict(exp="2365220", ccd=0, wcs=w, shape=(1000, 1000), psf_path=str(p_good)),
        dict(exp="2365221", ccd=0, wcs=w, shape=(1000, 1000), psf_path=str(p_bad)),
    ]
    mean_psf, summary = cf.tile_mean_psf(w, (1000, 1000), ccds, n_grid=4, size=25)
    assert mean_psf is not None
    assert summary["n_ccd_models"] == 1
    assert summary["mean_psf"]["g1"] == pytest.approx(0.05, abs=5e-3)
    assert summary["mean_psf"]["g2"] == pytest.approx(-0.03, abs=5e-3)


def test_write_conv_format(tmp_path):
    ker, _ = cf.counter_kernel(_moffat_stamp(4.0, 0.03, -0.02), size=15)
    p = tmp_path / "counter.conv"
    dk.write_conv(str(p), ker, "unit test kernel")
    lines = [ln for ln in p.read_text().splitlines() if ln.strip()]
    assert lines[0] == "CONV NORM"
    assert lines[1].startswith("# ")
    mat = np.loadtxt(lines[2:])
    assert mat.shape == (15, 15)
    assert np.isclose(mat.sum(), 1.0, atol=1e-5)
