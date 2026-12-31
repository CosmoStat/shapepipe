"""FOCAL-PLANE CAMERA GEOMETRY FOR MULTI-CCD PIXEL PSF FITTING.

Parameterizes the detector mosaic (number of science CCDs, pixel scale, chip
dimensions, focal-plane centers, and 90-degree quarter-turn orientations) so
``jax_psf_package`` fits MegaCam (40 CCDs) and Subaru Hyper Suprime-Cam (104
science CCDs) with the same code and zero duplication.

HSC detector centers and orientations are taken directly from the official LSST
``obs_subaru`` camera definition (``hsc/camera/camera.py``, Miyazaki et al.
2018, Bosch et al. 2018; 0.015 mm/pix, 11.2 arcsec/mm = 0.168 arcsec/pix,
2048 x 4176 active pixels per science CCD, CCDs 100-103 rotated by +-90 deg).
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from shapepipe.modules.psfex_reg_package import psfex_reg as R


# Official LSST obs_subaru HSC science CCDs (0..103): (fp_x_pix, fp_y_pix, rot90)
# where fp_{x,y}_pix = offset_{x,y}_mm / 0.015 and rot90 = round(yawDeg / 90) % 4
# is the number of 90-deg CCW quarter-turns from CCD local (x, y) to focal plane.
_HSC_CCDS: tuple[tuple[float, float, int], ...] = (
    ( 14861.08,  -6629.29, 2),  #   0
    ( 14861.25,  -2150.71, 2),  #   1
    ( 14861.61,   2324.13, 2),  #   2
    ( 14860.90,   6801.66, 2),  #   3
    ( 12736.52, -11104.21, 2),  #   4
    ( 12737.10,  -6627.90, 2),  #   5
    ( 12737.60,  -2151.59, 2),  #   6
    ( 12740.74,   2322.94, 2),  #   7
    ( 12738.40,   6802.13, 2),  #   8
    ( 12738.00,  11277.68, 2),  #   9
    ( 10614.27, -11103.46, 2),  #  10
    ( 10616.06,  -6629.15, 2),  #  11
    ( 10614.16,  -2147.63, 2),  #  12
    ( 10613.55,   2324.78, 2),  #  13
    ( 10617.91,   6800.25, 2),  #  14
    ( 10615.43,  11277.41, 2),  #  15
    (  8489.37, -10881.57, 0),  #  16
    (  8490.20,  -6401.94, 0),  #  17
    (  8491.33,  -1927.58, 0),  #  18
    (  8492.64,   2323.79, 2),  #  19
    (  8490.86,   6801.58, 2),  #  20
    (  8495.42,  11274.63, 2),  #  21
    (  6365.74, -15353.45, 0),  #  22
    (  6369.73, -10878.72, 0),  #  23
    (  6370.05,  -6402.20, 0),  #  24
    (  6369.03,  -1924.57, 0),  #  25
    (  6369.54,   2323.60, 2),  #  26
    (  6370.54,   6801.21, 2),  #  27
    (  6373.22,  11275.95, 2),  #  28
    (  6368.58,  15753.83, 2),  #  29
    (  4245.91, -15353.81, 0),  #  30
    (  4243.72, -10879.82, 0),  #  31
    (  4243.29,  -6403.10, 0),  #  32
    (  4247.59,  -1926.10, 0),  #  33
    (  4246.04,   2323.65, 2),  #  34
    (  4244.97,   6801.10, 2),  #  35
    (  4247.17,  11275.93, 2),  #  36
    (  4245.84,  15754.11, 2),  #  37
    (  2122.03, -15353.88, 0),  #  38
    (  2119.64, -10877.39, 0),  #  39
    (  2121.78,  -6401.97, 0),  #  40
    (  2123.02,  -1923.94, 0),  #  41
    (  2125.35,   2324.09, 2),  #  42
    (  2123.68,   6801.51, 2),  #  43
    (  2124.32,  11278.40, 2),  #  44
    (  2123.59,  15753.62, 2),  #  45
    (    -1.62, -15354.40, 0),  #  46
    (    -2.98, -10878.12, 0),  #  47
    (    -0.66,  -6402.65, 0),  #  48
    (     0.28,  -1925.76, 0),  #  49
    (     0.70,   2325.48, 2),  #  50
    (     2.30,   6800.68, 2),  #  51
    (    -0.15,  11279.73, 2),  #  52
    (     1.23,  15753.02, 2),  #  53
    ( -2124.06, -15355.02, 0),  #  54
    ( -2125.02, -10877.59, 0),  #  55
    ( -2122.67,  -6400.98, 0),  #  56
    ( -2123.83,  -1926.79, 0),  #  57
    ( -2121.87,   2324.64, 2),  #  58
    ( -2121.57,   6802.57, 2),  #  59
    ( -2119.82,  11278.65, 2),  #  60
    ( -2121.77,  15754.23, 2),  #  61
    ( -4245.14, -15354.47, 0),  #  62
    ( -4247.68, -10878.23, 0),  #  63
    ( -4247.11,  -6400.36, 0),  #  64
    ( -4245.93,  -1924.77, 0),  #  65
    ( -4244.82,   2325.30, 2),  #  66
    ( -4244.55,   6803.70, 2),  #  67
    ( -4244.48,  11277.26, 2),  #  68
    ( -4243.98,  15754.40, 2),  #  69
    ( -6373.22, -15352.97, 0),  #  70
    ( -6369.97, -10877.90, 0),  #  71
    ( -6368.16,  -6400.99, 0),  #  72
    ( -6371.08,  -1926.52, 0),  #  73
    ( -6367.54,   2326.12, 2),  #  74
    ( -6368.01,   6803.56, 2),  #  75
    ( -6368.88,  11279.99, 2),  #  76
    ( -6367.36,  15754.72, 2),  #  77
    ( -8490.69, -10880.12, 0),  #  78
    ( -8491.39,  -6399.94, 0),  #  79
    ( -8491.61,  -1924.08, 0),  #  80
    ( -8492.59,   2328.36, 2),  #  81
    ( -8491.90,   6801.95, 2),  #  82
    ( -8490.91,  11278.15, 2),  #  83
    (-10614.41, -10877.58, 0),  #  84
    (-10614.65,  -6401.01, 0),  #  85
    (-10615.67,  -1922.50, 0),  #  86
    (-10617.99,   2549.73, 0),  #  87
    (-10616.10,   7028.13, 0),  #  88
    (-10614.50,  11503.76, 0),  #  89
    (-12737.89, -10875.50, 0),  #  90
    (-12738.51,  -6400.98, 0),  #  91
    (-12737.75,  -1923.33, 0),  #  92
    (-12739.82,   2551.60, 0),  #  93
    (-12737.14,   7029.70, 0),  #  94
    (-12736.72,  11504.26, 0),  #  95
    (-14861.60,  -6401.36, 0),  #  96
    (-14861.73,  -1923.30, 0),  #  97
    (-14862.99,   2552.97, 0),  #  98
    (-14862.74,   7030.61, 0),  #  99
    (  9588.26, -14289.16, 3),  # 100
    (  9591.73,  14690.27, 3),  # 101
    ( -9591.84, -14290.21, 1),  # 102
    ( -9588.18,  14689.29, 1),  # 103
)


@dataclass(frozen=True)
class CameraGeometry:
    """Focal-plane mosaic geometry for multi-CCD PSF fitting."""

    name: str
    n_ccds: int
    ccd_nx: float
    ccd_ny: float
    xc: float
    lx: float
    yc: float
    ly: float
    pixel_scale_arcsec: float
    fp_poly_x0: float
    fp_poly_y0: float
    fp_poly_scale: float
    fp_poly_degree: int
    fp_poly_rms: float
    ccd_centers_fp: tuple[tuple[float, float], ...]
    ccd_rot90: tuple[int, ...]

    @property
    def arcmin_per_pix(self) -> float:
        return self.pixel_scale_arcsec / 60.0

    def ccd_center_fp(self, ccd: int) -> tuple[float, float]:
        return self.ccd_centers_fp[int(ccd)]

    def rot90(self, ccd: int) -> int:
        """Number of 90-deg CCW quarter-turns from CCD local (x, y) to focal plane."""
        return self.ccd_rot90[int(ccd)]

    def ccd_half_size_fp(self, ccd: int) -> tuple[float, float]:
        """Half-width (LX_fp, LY_fp) of ``ccd`` along focal-plane (x, y) [pix]."""
        if self.rot90(ccd) % 2 == 1:
            return self.ly, self.lx
        return self.lx, self.ly

    def ccd_coordinates(self, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Local normalized CCD coordinates ``(u_loc, v_loc)`` in ``[-1, 1]``."""
        p = np.asarray(pos, dtype=np.float64)
        return (p[:, 0] - self.xc) / self.lx, (p[:, 1] - self.yc) / self.ly

    def local_uv_to_fp_uv(
        self, ccd: int, u_loc: np.ndarray, v_loc: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Rotate local ``(u_loc, v_loc)`` into focal-plane-aligned ``(u_fp, v_fp)``."""
        u = np.asarray(u_loc, dtype=np.float64)
        v = np.asarray(v_loc, dtype=np.float64)
        k = self.rot90(ccd)
        if k == 0:
            return u, v
        if k == 1:
            return -v, u
        if k == 2:
            return -u, -v
        return v, -u

    def local_offset_to_fp(self, ccd: int, off_loc: np.ndarray) -> np.ndarray:
        """Rotate local sub-pixel offsets ``(N, 2)`` = ``(dx, dy)`` into focal plane."""
        o = np.asarray(off_loc, dtype=np.float64)
        k = self.rot90(ccd)
        if k == 0:
            return o.copy()
        if k == 1:
            return np.column_stack([-o[:, 1], o[:, 0]])
        if k == 2:
            return -o
        return np.column_stack([o[:, 1], -o[:, 0]])

    def rotate_stamp_to_fp(self, stamp_loc: np.ndarray, ccd: int) -> np.ndarray:
        """Rotate 2D stamp(s) ``(..., H, W)`` from local CCD frame to focal-plane frame."""
        k = self.rot90(ccd)
        if k == 0:
            return np.array(stamp_loc, copy=True)
        return np.rot90(stamp_loc, -k, axes=(-2, -1)).copy()

    def rotate_stamp_to_local(self, stamp_fp: np.ndarray, ccd: int) -> np.ndarray:
        """Rotate 2D stamp(s) ``(..., H, W)`` from focal-plane frame to local CCD frame."""
        k = self.rot90(ccd)
        if k == 0:
            return np.array(stamp_fp, copy=True)
        return np.rot90(stamp_fp, k, axes=(-2, -1)).copy()

    def global_basis_to_local(self, basis_fp: np.ndarray, ccd: int) -> np.ndarray:
        """Transform focal-plane Legendre basis ``(6, ny, nx)`` to local CCD frame.

        Preserves ``sum_m psi_loc(u_loc, v_loc)[m] * B_loc[m] == rot_to_local(
        sum_m psi_fp(u_fp, v_fp)[m] * B_fp[m])`` for all 4 quarter-turns ``k``.
        """
        k = self.rot90(ccd)
        loc = self.rotate_stamp_to_local(basis_fp, ccd)
        if k == 0:
            return loc
        if k == 2:
            loc[1] *= -1.0
            loc[2] *= -1.0
            return loc
        out = np.empty_like(loc)
        out[0] = loc[0]
        if k == 1:
            # u_fp = -v_loc, v_fp = +u_loc
            out[1] = loc[2]
            out[2] = -loc[1]
        else:
            # k == 3: u_fp = +v_loc, v_fp = -u_loc
            out[1] = -loc[2]
            out[2] = loc[1]
        out[3] = loc[5]
        out[4] = -loc[4]
        out[5] = loc[3]
        return out

    def psfex_to_ortho_matrix(self) -> np.ndarray:
        """6x6 matrix mapping CCD-local PSFEx monomials to Legendre basis."""
        x = self.xc + self.lx * R._UV_NODES[:, 0]
        y = self.yc + self.ly * R._UV_NODES[:, 1]
        phi = R.psfex_design((x - self.xc) / self.lx, (y - self.yc) / self.ly)
        return np.linalg.solve(R._PSI_NODES, phi)

    def focal_plane_poly(self, fx: np.ndarray, fy: np.ndarray) -> np.ndarray:
        """Monomials of degree up to ``fp_poly_degree`` at focal-plane pixels."""
        x = (np.asarray(fx, dtype=np.float64) - self.fp_poly_x0) / self.fp_poly_scale
        y = (np.asarray(fy, dtype=np.float64) - self.fp_poly_y0) / self.fp_poly_scale
        return np.column_stack(
            [
                x**i * y ** (d - i)
                for d in range(self.fp_poly_degree + 1)
                for i in range(d + 1)
            ]
        )


MEGACAM = CameraGeometry(
    name="megacam",
    n_ccds=40,
    ccd_nx=R.CCD_NX,
    ccd_ny=R.CCD_NY,
    xc=R.XC,
    lx=R.LX,
    yc=R.YC,
    ly=R.LY,
    pixel_scale_arcsec=0.187,
    fp_poly_x0=R.XC,
    fp_poly_y0=-200.0,
    fp_poly_scale=1e4,
    fp_poly_degree=R.JOINT_FP_DEGREE,
    fp_poly_rms=R.JOINT_FP_RMS,
    ccd_centers_fp=tuple(R.ccd_center_fp(c) for c in range(40)),
    ccd_rot90=tuple(2 if R.is_top_ccd(c) else 0 for c in range(40)),
)

HSC = CameraGeometry(
    name="hsc",
    n_ccds=104,
    ccd_nx=2048.0,
    ccd_ny=4176.0,
    xc=1023.5,
    lx=1024.0,
    yc=2087.5,
    ly=2088.0,
    pixel_scale_arcsec=0.168,
    fp_poly_x0=0.0,
    fp_poly_y0=0.0,
    fp_poly_scale=17500.0,
    fp_poly_degree=8,
    fp_poly_rms=0.10,
    ccd_centers_fp=tuple((x, y) for x, y, _ in _HSC_CCDS),
    ccd_rot90=tuple(k for _, _, k in _HSC_CCDS),
)

CAMERAS = {"megacam": MEGACAM, "hsc": HSC}


def get_camera(name: str) -> CameraGeometry:
    """Return the :class:`CameraGeometry` for ``name`` ('megacam' or 'hsc')."""
    key = str(name).strip().lower()
    if key not in CAMERAS:
        raise ValueError(f"Unknown camera {name!r}; expected one of {sorted(CAMERAS)}")
    return CAMERAS[key]
