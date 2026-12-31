"""PSF STAR FIELD.

The grid on which a ``.psf`` file holds the correction to a CCD's PSF model that follows
the PSF between the stars:

``STAR_FIELD``
    The correction ``(dg1, dg2, dT/T)``, in the pixel frame, on a grid spanning the CCD,
    ``(4, 3, GRID_NY, GRID_NX)``, one index per ``*_SLOT`` of
    :mod:`~shapepipe.modules.psfex_interp_package.psfex_interp`. A fourth component is
    the brighter-fatter effect's own stamp.
``STAR_FIELD_STAMPS``
    The derivative of the CCD's model stamp with respect to each of them,
    ``(3, n_model, n_model)``.

:func:`~shapepipe.modules.psfex_interp_package.psfex_interp.star_field_stamps`
adds their product to the model stamps wherever the PSF is evaluated.
"""

import galsim
import numpy as np
from scipy.ndimage import map_coordinates

from shapepipe.modules.psfex_reg_package import psfex_reg as reg
from shapepipe.modules.psfex_reg_package.camera import MEGACAM, CameraGeometry

ARCMIN = 0.187 / 60  # arcmin per pixel
GRID_NX, GRID_NY = 9, 19  # nodes 0.8 arcmin apart, edges included


def moments(stamps, masks=None):
    """Adaptive moments ``(g1, g2, T)`` of stamps in the pixel frame, NaN where
    the measurement fails."""
    out = np.full((len(stamps), 3), np.nan)
    for i, stamp in enumerate(stamps):
        bad = None if masks is None else galsim.Image(masks[i].astype(np.int32))
        m = galsim.hsm.FindAdaptiveMom(
            galsim.Image(np.ascontiguousarray(stamp, dtype=float)),
            badpix=bad,
            strict=False,
        )
        if not m.error_message:
            shape = m.observed_shape
            out[i] = shape.g1, shape.g2, 2 * m.moments_sigma**2
    return out


def points(ccd, u, v, camera: CameraGeometry = MEGACAM):
    """Focal-plane geometry of points at ``u, v`` in [-1, 1] on a CCD, given in
    the CCD's own frame."""
    u_fp, v_fp = camera.local_uv_to_fp_uv(ccd, u, v)
    cx, cy = camera.ccd_center_fp(ccd)
    lx_fp, ly_fp = camera.ccd_half_size_fp(ccd)
    x, y = cx + u_fp * lx_fp, cy + v_fp * ly_fp
    return {
        "ccd": np.full(len(u_fp), ccd),
        "xy": np.column_stack([x, y]) * camera.arcmin_per_pix,
        "modes": reg.ortho_design(u_fp, v_fp),
        "poly": camera.focal_plane_poly(x, y) * camera.fp_poly_rms,
    }


def grid_nodes():
    """``(u, v)`` of the grid nodes, the v axis varying slowest."""
    v, u = np.meshgrid(
        np.linspace(-1, 1, GRID_NY), np.linspace(-1, 1, GRID_NX), indexing="ij"
    )
    return u.ravel(), v.ravel()


def on_ccd_grid(grid, pos, camera: CameraGeometry = MEGACAM):
    """Bilinear values ``(n, k)`` at pixel positions ``pos`` of ``k`` maps
    ``(k, ny, nx)`` whose nodes span the CCD edge to edge."""
    u, v = camera.ccd_coordinates(np.asarray(pos, dtype=float))
    ny, nx = grid.shape[1:]
    at = [(v + 1) / 2 * (ny - 1), (u + 1) / 2 * (nx - 1)]
    return np.column_stack(
        [map_coordinates(g, at, order=1, mode="nearest") for g in grid]
    )
