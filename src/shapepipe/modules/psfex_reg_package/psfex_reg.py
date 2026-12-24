"""MEGACAM'S FOCAL PLANE.

Where the CCDs lie, and the bases in which a PSF model varies: over each CCD the
unit-variance orthonormal Legendre basis on ``[-1, 1]^2``

    psi(u, v) = [1, sqrt(3)*u, sqrt(3)*v, sqrt(5)*P2(u), 3*u*v, sqrt(5)*P2(v)]

which a ``.psf`` file holds as PSFEx's monomials ``[1, x, x^2, y, x*y, y^2]``, and over
the focal plane a polynomial.
"""

import math
import os
import re

import numpy as np

CCD_NX = 2048.0
CCD_NY = 4612.0
XC = 1024.5
LX = 1024.0
YC = 2306.5
LY = 2306.0

_UV_NODES = np.array(
    [
        [0.0, 0.0],
        [1.0, 0.0],
        [-1.0, 0.0],
        [0.0, 1.0],
        [0.0, -1.0],
        [1.0, 1.0],
    ],
    dtype=np.float64,
)


def ortho_design(u, v):
    """Evaluate the unit-variance orthonormal Legendre basis on [-1, 1]^2."""
    u = np.asarray(u, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    return np.column_stack(
        [
            np.ones_like(u),
            math.sqrt(3.0) * u,
            math.sqrt(3.0) * v,
            math.sqrt(5.0) * 0.5 * (3.0 * u * u - 1.0),
            3.0 * u * v,
            math.sqrt(5.0) * 0.5 * (3.0 * v * v - 1.0),
        ]
    )


def psfex_design(xs, ys):
    """Evaluate PSFEx degree-2 monomials [1, x, x^2, y, x*y, y^2]."""
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    return np.column_stack([np.ones_like(xs), xs, xs * xs, ys, xs * ys, ys * ys])


_PSI_NODES = ortho_design(_UV_NODES[:, 0], _UV_NODES[:, 1])


def psfex_to_ortho_matrix(polzero1, polscal1, polzero2, polscal2):
    """Return 6x6 matrix mapping PSFEx monomial basis B to Legendre basis L."""
    x = XC + LX * _UV_NODES[:, 0]
    y = YC + LY * _UV_NODES[:, 1]
    phi = psfex_design((x - polzero1) / polscal1, (y - polzero2) / polscal2)
    return np.linalg.solve(_PSI_NODES, phi)


def ccd_coordinates(pos):
    """``(u, v)`` in [-1, 1] across the CCD of pixel positions ``(n, 2)``."""
    return (pos[:, 0] - XC) / LX, (pos[:, 1] - YC) / LY


def is_top_ccd(ccd):
    """Return True for MegaCam top-half CCDs rotated 180 deg vs bottom half."""
    return (ccd < 18) or (ccd in (36, 37))


def ccd_center_fp(ccd):
    """Return MegaCam CCD center (X_FP, Y_FP) in global focal-plane pixels."""
    x_gap, y_gap = 70.0, 425.0
    if ccd < 9:
        xs, ys = (ccd - 4) * (x_gap + CCD_NX), y_gap + CCD_NY
    elif ccd < 18:
        xs, ys = (ccd - 13) * (x_gap + CCD_NX), 0.0
    elif ccd < 27:
        xs, ys = (ccd - 22) * (x_gap + CCD_NX), -(y_gap + CCD_NY)
    elif ccd < 36:
        xs, ys = (ccd - 31) * (x_gap + CCD_NX), -2.0 * (y_gap + CCD_NY)
    elif ccd == 36:
        xs, ys = -5.0 * (x_gap + CCD_NX), 0.0
    elif ccd == 37:
        xs, ys = 5.0 * (x_gap + CCD_NX), 0.0
    elif ccd == 38:
        xs, ys = -5.0 * (x_gap + CCD_NX), -(y_gap + CCD_NY)
    elif ccd == 39:
        xs, ys = 5.0 * (x_gap + CCD_NX), -(y_gap + CCD_NY)
    else:
        raise ValueError(f"Invalid MegaCam CCD id {ccd}")
    return xs + XC, ys + YC


def local_to_global(basis, ccd):
    """Rotate local Legendre basis (6, ny, nx) into sky-aligned focal-plane frame."""
    if not is_top_ccd(ccd):
        return basis.copy()
    glob = basis[:, ::-1, ::-1].copy()
    glob[1] *= -1.0
    glob[2] *= -1.0
    return glob


JOINT_FP_DEGREE = 8
JOINT_FP_RMS = 0.1  # prior rms of each focal-plane polynomial coefficient


def focal_plane_poly(x, y):
    """Monomials of degree up to ``JOINT_FP_DEGREE`` at focal-plane pixels."""
    x, y = (x - XC) / 1e4, (y + 200.0) / 1e4
    return np.column_stack(
        [x**i * y ** (d - i) for d in range(JOINT_FP_DEGREE + 1) for i in range(d + 1)]
    )


def _ccd_id_from_path(path):
    """The CCD number of ``...-<exp>-<ccd>.<ext>``."""
    return int(re.search(r"-(\d+)\.[^.]+$", os.path.basename(path)).group(1))
