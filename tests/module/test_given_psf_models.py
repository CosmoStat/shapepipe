"""The psfex_reg runner takes given PSF models instead of fitting."""

import configparser
import io
import logging
import tarfile

import pytest

from shapepipe.modules.psfex_reg_runner import psfex_reg_runner, use_given_models


def test_given_models_are_unpacked_for_the_stars_exposure(tmp_path):
    for exposure, content in (("2236653", b"right"), ("2236948", b"wrong")):
        with tarfile.open(tmp_path / f"{exposure}.tar", "w") as tar:
            for name in (f"star_split_ratio_90-{exposure}-3.psf",
                         f"validation_psf-{exposure}-3.fits"):
                info = tarfile.TarInfo(name)
                info.size = len(content)
                tar.addfile(info, io.BytesIO(content))
    out = tmp_path / "output"
    n = use_given_models(
        str(tmp_path), "/x/star_split_ratio_90-2236653-17.fits", str(out)
    )
    assert n == 1
    assert [p.name for p in out.iterdir()] == ["star_split_ratio_90-2236653-3.psf"]
    assert (out / "star_split_ratio_90-2236653-3.psf").read_bytes() == b"right"


@pytest.mark.parametrize("prior", ["zero", "fp_global", "joint_stars", "jax_pixel"])
def test_a_psf_fitted_with_psfex_refuses_given_models(tmp_path, monkeypatch, prior):
    """These options would measure the galaxies with their own fit."""
    monkeypatch.setenv("SP_GIVEN_PSF_DIR", str(tmp_path))
    config = configparser.ConfigParser()
    config.getexpanded = config.get
    config["PSFEX_REG_RUNNER"] = {"PRIOR_MODE": prior}
    with pytest.raises(ValueError, match=f"SP_GIVEN_PSF_DIR .*{prior}"):
        psfex_reg_runner([], {"output": str(tmp_path)}, "-1", config,
                         "PSFEX_REG_RUNNER", logging.getLogger(__name__))
