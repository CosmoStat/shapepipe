"""The stamps of the PSF fit and of the shape fit have one size."""

import configparser
from pathlib import Path

import pytest

from shapepipe.modules.ngmix_package.ngmix import STAMP_SIZE

CONFIG = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis"


@pytest.mark.decision("postage_stamp_size")
def test_detection_cuts_stamps_of_the_size_ngmix_fits():
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(CONFIG / "config_exp_jax_psf.ini")
    assert parser.getint("DETECTION_RUNNER", "STAMP_SIZE") == STAMP_SIZE
