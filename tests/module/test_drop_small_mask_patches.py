"""drop_small_mask_patches unmasks patches up to the size limit and nothing else."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/python/drop_small_mask_patches.py"
spec = importlib.util.spec_from_file_location("drop_small_mask_patches", SCRIPT)
dsp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dsp)


def test_nested_grid_is_healpix_nested_order():
    hp = pytest.importorskip("healpy")
    x, y, face = hp.pix2xyf(64, dsp.nested_grid(64), nest=True)
    assert (face == 0).all()
    assert (x == np.arange(64)[None, :]).all()
    assert (y == np.arange(64)[:, None]).all()


def test_small_patches():
    image = np.zeros((32, 32), bool)
    image[4:8, 4:8] = True  # 16 pixels
    image[4:8, 20:24] = image[8, 24] = True  # 17, joined by a corner
    image[20, 20] = True
    image[31, 10:12] = True  # touches the border
    expected = np.zeros_like(image)
    expected[4:8, 4:8] = expected[20, 20] = True
    np.testing.assert_array_equal(dsp.small_patches(image, 16), expected)
