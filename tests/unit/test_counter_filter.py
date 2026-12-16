"""Unit tests for the counter-stretched SExtractor filter."""

import galsim
import numpy as np
import pytest
from scipy.signal import fftconvolve

from shapepipe.modules.psfex_interp_package import counter_filter as cf


def _moffat_stamp(fwhm, g1, g2, beta=3.5, size=25):
    psf = galsim.Moffat(beta=beta, fwhm=fwhm).shear(g1=g1, g2=g2)
    img = psf.drawImage(nx=size, ny=size, scale=1.0)
    arr = img.array.astype(np.float64)
    return arr / arr.sum()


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
    ref_ker, ref_info = cf.counter_kernel(_moffat_stamp(4.0, 0.0, 0.0), size=15)
    psf = _moffat_stamp(fwhm, g1, g2)
    ker, info = cf.counter_kernel(psf, size=15)
    conv = fftconvolve(psf, ker, mode="full")
    cg1, cg2, _ = cf.measure_hsm(conv)
    assert np.hypot(cg1, cg2) < 2e-4
    # Kernel must be stretched opposite to PSF.
    assert info["g1"] * g1 + info["g2"] * g2 < 0
    # L2 noise norm matches the round 3-px Gaussian closely.
    assert np.isclose(info["l2_norm"], ref_info["l2_norm"], rtol=0.02)


def test_fallback_when_no_psf():
    ker, info = cf.counter_kernel(None, size=15)
    assert info["fallback"] is True
    assert np.isclose(ker.sum(), 1.0, atol=1e-12)
    assert abs(info["g1"]) < 1e-4 and abs(info["g2"]) < 1e-4


def test_write_sex_conv_format(tmp_path):
    ker, _ = cf.counter_kernel(_moffat_stamp(4.0, 0.03, -0.02), size=15)
    p = tmp_path / "counter.conv"
    cf.write_sex_conv(str(p), ker, "unit test kernel")
    lines = [ln for ln in p.read_text().splitlines() if ln.strip()]
    assert lines[0] == "CONV NORM"
    assert lines[1].startswith("# ")
    mat = np.loadtxt(lines[2:])
    assert mat.shape == (15, 15)
    assert np.isclose(mat.sum(), 1.0, atol=1e-6)
