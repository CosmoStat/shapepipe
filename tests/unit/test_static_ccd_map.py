"""Static per-CCD map added to the PSF's star-field grid."""

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package import star_field as sf

COMMITTED_MAP = (
    Path(__file__).resolve().parents[2]
    / "workflow" / "config" / "cfis" / "psf" / "static_ccd_map_deg4.npz"
)


def _legendre_at_pixels(x, y, coef, degree):
    """Map evaluated at CCD pixel positions, as it was fitted to the stars."""
    u, v = (x - reg.XC) / reg.LX, (y - reg.YC) / reg.LY
    leg = np.polynomial.legendre.legval
    eye = np.eye(degree + 1)
    design = np.column_stack(
        [leg(u, eye[i]) * leg(v, eye[j])
         for i in range(degree + 1) for j in range(degree + 1 - i)]
    )
    return design @ coef


def test_grid_matches_the_map_at_each_node_pixel(tmp_path):
    rng = np.random.default_rng(4)
    degree = 4
    coef = rng.normal(0, 1e-3, (40, 15, 2))
    path = tmp_path / "map.npz"
    np.savez(path, coef=coef, degree=degree)
    grids = sf.static_ccd_map(path)
    u, v = sf.grid_nodes()
    x, y = reg.XC + u * reg.LX, reg.YC + v * reg.LY
    for ccd in rng.choice(40, 5, replace=False):
        want = _legendre_at_pixels(x, y, coef[ccd], degree)
        np.testing.assert_allclose(
            grids[ccd], want.T.reshape(2, sf.GRID_NY, sf.GRID_NX), rtol=1e-12
        )


def test_committed_map_is_small_and_covers_every_ccd():
    grids = sf.static_ccd_map(COMMITTED_MAP)
    assert sorted(grids) == list(range(40))
    amp = np.array([np.abs(g).max() for g in grids.values()])
    assert (amp > 0).all() and amp.max() < 0.01


def _psf_file(path, grid):
    hdul = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(grid.astype(np.float32), name="STAR_FIELD")])
    hdul.writeto(path)


def test_add_static_ccd_map_adds_shapes_to_both_slots_once(tmp_path):
    rng = np.random.default_rng(9)
    grid = rng.normal(0, 1e-3, (2, 3, sf.GRID_NY, sf.GRID_NX))
    psf = tmp_path / "star_split_ratio_80-2575638-12.psf"
    _psf_file(psf, grid)
    ccd_map = sf.static_ccd_map(COMMITTED_MAP)
    sf.add_static_ccd_map(psf, 12, ccd_map, COMMITTED_MAP.name)
    with fits.open(psf) as h:
        out = h["STAR_FIELD"].data.astype(float)
        assert h["STAR_FIELD"].header["SCCDMAP"] == COMMITTED_MAP.name
    for slot in (0, 1):
        np.testing.assert_allclose(out[slot, :2], grid[slot, :2] + ccd_map[12], atol=1e-7)
        np.testing.assert_allclose(out[slot, 2], grid[slot, 2], atol=1e-7)
    with pytest.raises(RuntimeError, match="already"):
        sf.add_static_ccd_map(psf, 12, ccd_map, COMMITTED_MAP.name)


def test_modes_without_star_field_refuse_the_map():
    with pytest.raises(ValueError, match="no STAR_FIELD"):
        reg.regularize_exposure_psfs(
            prior_mode="fp_global", lambda_quad=1.0,
            static_ccd_map_path=str(COMMITTED_MAP),
        )
