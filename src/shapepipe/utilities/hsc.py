"""HSC COADD AND NATIVE LSST COADDPSF READER.

Pure-Python reader for Subaru/HSC coadd FITS files (WHIGS g-band, WISHES
z-band, and LSST deepCoadd_calexp products) that evaluates the embedded LSST
``CoaddPsf`` archive directly without requiring the LSST Science Pipelines
stack, extracts ShapePipe-compatible postage stamps, and estimates per-tile
astrometric offsets against a reference catalogue.

"""

import os
import re
from dataclasses import dataclass
from typing import Optional

import galsim
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import distance_transform_edt, map_coordinates
from scipy.spatial import cKDTree
from sqlitedict import SqliteDict

try:
    import fitsio
except ImportError:  # pragma: no cover - optional extra outside container
    fitsio = None

DEFAULT_BAD_MASK_PLANES = (
    "BAD",
    "SAT",
    "NO_DATA",
    "EDGE",
    "SUSPECT",
    "UNMASKEDNAN",
)

_KEY_VAL_RE = re.compile(r"^\s*([A-Za-z0-9_]+)\s*=\s*(.+?)\s*$")
_BEGIN_RE = re.compile(r"Begin\s+([A-Za-z0-9_]+)")
_END_RE = re.compile(r"End\s+([A-Za-z0-9_]+)")


# Flag of a visit's cosmic rays: weightmask's bit, which ngmix interpolates over.
COSMIC_RAY = 4

# Distance [pixels] within which a pixel of the z coadd that lost a visit costs a
# galaxy its z band: the CoaddPsf is wrong there, by 6% in size on average.
PSF_WRONG_REACH = 1.5

# Side [pixels] of the cells in which a visit's sky is matched to its coadd's, and the
# least share of a cell's pixels that must be blank for it to count.
SKY_CELL = 128
SKY_CELL_BLANK = 0.1


def psf_wrong_at(psf_wrong, row, col):
    """Whether a pixel within ``PSF_WRONG_REACH`` of a stamp position has the wrong PSF."""
    r, c = np.nonzero(psf_wrong)
    return bool((np.hypot(r - row, c - col) <= PSF_WRONG_REACH).any())


def wishes_z_names(x, y):
    """Names a tile's WISHES HSC z coadd may have, the archive's first.

    The archive pads the first number of tile ``XXX.YYY`` with no zero
    (``WISHES.52.336.z.fits``); the padded name follows where it differs.
    """
    return list(dict.fromkeys(
        [f"WISHES.{int(x)}.{int(y):03d}.z.fits",
         f"WISHES.{int(x):03d}.{int(y):03d}.z.fits"]
    ))


@dataclass(frozen=True)
class AstrometricOffset:
    """Per-tile tangent-plane astrometric offset (HSC minus reference).

    Attributes
    ----------
    dra_arcsec : float
        Median ``(ra_hsc - ra_ref) * cos(dec_ref)`` in arcseconds.
    ddec_arcsec : float
        Median ``(dec_hsc - dec_ref)`` in arcseconds.
    err_ra_arcsec : float
        Standard error on ``dra_arcsec`` (robust MAD / sqrt(N)).
    err_dec_arcsec : float
        Standard error on ``ddec_arcsec`` (robust MAD / sqrt(N)).
    scatter_ra_arcsec : float
        Robust per-object scatter in RA (1.4826 * MAD) in arcseconds.
    scatter_dec_arcsec : float
        Robust per-object scatter in Dec (1.4826 * MAD) in arcseconds.
    n_matched : int
        Number of sigma-clipped matched objects used in the estimate.

    """

    dra_arcsec: float
    ddec_arcsec: float
    err_ra_arcsec: float
    err_dec_arcsec: float
    scatter_ra_arcsec: float
    scatter_dec_arcsec: float
    n_matched: int


@dataclass
class HscStampBundle:
    """Postage stamps extracted from an HSC coadd for ShapePipe consumption.

    Attributes
    ----------
    image : numpy.ndarray
        ``(N, S, S)`` float32 coadd image stamps (zero-filled where invalid).
    weight : numpy.ndarray
        ``(N, S, S)`` float32 inverse-variance stamps (zero on masked pixels).
    flag : numpy.ndarray
        ``(N, S, S)`` int32 bitmask stamps (0 on clean pixels).
    mask : numpy.ndarray
        ``(N, S, S)`` int32 LSST bitmask stamps, every plane (0 off the coadd).
    psf : numpy.ndarray or None
        ``(N, S, S)`` float64 native ``CoaddPsf`` stamps, or ``None`` if
        ``eval_psf=False``.
    int_pos : numpy.ndarray
        ``(N, 2)`` int array of rounded ``[row, col]`` stamp centres.
    offsets : numpy.ndarray
        ``(N, 2)`` float array of sub-pixel ``[row, col]`` offsets
        ``pixel_pos_rc - int_pos`` in ``[-0.5, 0.5]``.
    pixel_pos : numpy.ndarray
        ``(N, 2)`` float array of 0-indexed ``[x, y]`` coadd coordinates.
    valid : numpy.ndarray
        ``(N,)`` boolean mask of objects with valid in-bounds stamps (and a
        valid PSF when ``eval_psf=True``).

    """

    image: np.ndarray
    weight: np.ndarray
    flag: np.ndarray
    mask: np.ndarray
    psf: Optional[np.ndarray]
    int_pos: np.ndarray
    offsets: np.ndarray
    pixel_pos: np.ndarray
    valid: np.ndarray


class TooFewMatches(ValueError):
    """Too few reference positions match on a coadd to align it with them."""


def estimate_astrometric_offset(
    ra_ref,
    dec_ref,
    ra_hsc,
    dec_hsc,
    max_sep_arcsec=0.5,
    clip_sigma=3.0,
    min_matches=10,
):
    """Estimate Per-Tile Astrometric Offset.

    Cross-match reference positions (for example bright CFIS r-band galaxies
    or proper-motion-corrected Gaia stars) against HSC positions and return
    the sigma-clipped median tangent-plane shift ``(HSC - ref)``.

    Parameters
    ----------
    ra_ref, dec_ref : array-like
        Reference right ascension and declination in degrees.
    ra_hsc, dec_hsc : array-like
        HSC right ascension and declination in degrees.
    max_sep_arcsec : float, optional
        Maximum nearest-neighbour matching radius in arcseconds (default 0.5).
    clip_sigma : float, optional
        Symmetric MAD-based clipping threshold (default 3.0).
    min_matches : int, optional
        Minimum matched sources required after clipping (default 10).

    Returns
    -------
    AstrometricOffset
        Estimated tangent-plane shift, uncertainties, scatter, and count.

    Raises
    ------
    TooFewMatches
        If fewer than ``min_matches`` sources survive matching and clipping.

    """
    ra_r = np.asarray(ra_ref, dtype=np.float64)
    dec_r = np.asarray(dec_ref, dtype=np.float64)
    ra_h = np.asarray(ra_hsc, dtype=np.float64)
    dec_h = np.asarray(dec_hsc, dtype=np.float64)

    m_r = np.isfinite(ra_r) & np.isfinite(dec_r)
    m_h = np.isfinite(ra_h) & np.isfinite(dec_h)
    ra_r, dec_r = ra_r[m_r], dec_r[m_r]
    ra_h, dec_h = ra_h[m_h], dec_h[m_h]
    if len(ra_r) < min_matches or len(ra_h) < min_matches:
        raise TooFewMatches(
            f"Need at least {min_matches} finite positions in both catalogues "
            f"(got {len(ra_r)} ref, {len(ra_h)} hsc)."
        )

    ra_rad = np.deg2rad(ra_r)
    ra0 = float(
        np.rad2deg(
            np.arctan2(np.mean(np.sin(ra_rad)), np.mean(np.cos(ra_rad)))
        )
        % 360.0
    )
    dec0 = float(np.median(dec_r))
    cos_dec0 = np.cos(np.deg2rad(dec0))

    def _to_tp_arcsec(ra, dec):
        dra = ((ra - ra0 + 180.0) % 360.0 - 180.0) * cos_dec0 * 3600.0
        ddec = (dec - dec0) * 3600.0
        return np.column_stack((dra, ddec))

    xy_r = _to_tp_arcsec(ra_r, dec_r)
    xy_h = _to_tp_arcsec(ra_h, dec_h)

    tree = cKDTree(xy_h)
    dist, idx = tree.query(xy_r, distance_upper_bound=max_sep_arcsec)
    matched = np.isfinite(dist) & (idx < len(xy_h))
    if int(np.sum(matched)) < min_matches:
        raise TooFewMatches(
            f"Only {int(np.sum(matched))} matches within {max_sep_arcsec}\" "
            f"(need {min_matches})."
        )

    cos_dec = np.cos(np.deg2rad(dec_r[matched]))
    dra = ((ra_h[idx[matched]] - ra_r[matched] + 180.0) % 360.0 - 180.0)
    dra = dra * cos_dec * 3600.0
    ddec = (dec_h[idx[matched]] - dec_r[matched]) * 3600.0

    keep = np.ones(len(dra), dtype=bool)
    for _ in range(3):
        med_ra = float(np.median(dra[keep]))
        med_dec = float(np.median(ddec[keep]))
        sig_ra = 1.4826 * float(np.median(np.abs(dra[keep] - med_ra)))
        sig_dec = 1.4826 * float(np.median(np.abs(ddec[keep] - med_dec)))
        if sig_ra <= 0.0 and sig_dec <= 0.0:
            break
        thr_ra = clip_sigma * sig_ra if sig_ra > 0.0 else np.inf
        thr_dec = clip_sigma * sig_dec if sig_dec > 0.0 else np.inf
        new_keep = (np.abs(dra - med_ra) <= thr_ra) & (
            np.abs(ddec - med_dec) <= thr_dec
        )
        if (
            np.array_equal(new_keep, keep)
            or int(np.sum(new_keep)) < min_matches
        ):
            break
        keep = new_keep

    n_used = int(np.sum(keep))
    if n_used < min_matches:
        raise TooFewMatches(
            f"Only {n_used} clipped matches remain (need {min_matches})."
        )

    med_ra = float(np.median(dra[keep]))
    med_dec = float(np.median(ddec[keep]))
    sig_ra = 1.4826 * float(np.median(np.abs(dra[keep] - med_ra)))
    sig_dec = 1.4826 * float(np.median(np.abs(ddec[keep] - med_dec)))
    inv_sqrt_n = 1.0 / np.sqrt(n_used)

    return AstrometricOffset(
        dra_arcsec=med_ra,
        ddec_arcsec=med_dec,
        err_ra_arcsec=sig_ra * inv_sqrt_n,
        err_dec_arcsec=sig_dec * inv_sqrt_n,
        scatter_ra_arcsec=sig_ra,
        scatter_dec_arcsec=sig_dec,
        n_matched=n_used,
    )


def apply_astrometric_offset(ra_deg, dec_deg, offset, sign=1.0):
    """Apply Tangent-Plane Astrometric Offset.

    Shift sky coordinates by ``sign * (dra_arcsec, ddec_arcsec)``. With
    ``sign=+1.0`` (default), maps reference-frame coordinates into the HSC
    frame when ``offset`` is ``(HSC - ref)``.

    Parameters
    ----------
    ra_deg, dec_deg : array-like
        Input sky coordinates in degrees.
    offset : AstrometricOffset or tuple of (float, float)
        Tangent-plane shift ``(dra_arcsec, ddec_arcsec)`` in arcseconds.
    sign : float, optional
        Direction multiplier (``+1.0`` forward, ``-1.0`` inverse).

    Returns
    -------
    ra_out, dec_out : numpy.ndarray
        Shifted sky coordinates in degrees (RA wrapped to ``[0, 360)``).

    """
    if isinstance(offset, AstrometricOffset):
        dra, ddec = offset.dra_arcsec, offset.ddec_arcsec
    else:
        dra, ddec = float(offset[0]), float(offset[1])

    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    cos_dec = np.cos(np.deg2rad(dec))
    ra_out = (ra + sign * dra / (3600.0 * cos_dec)) % 360.0
    dec_out = dec + sign * ddec / 3600.0
    return ra_out, dec_out


def _columns(table):
    """Column names of an archive table read by ``_read_fits_table_and_headers``."""
    if isinstance(table, dict):
        return tuple(table)
    return getattr(getattr(table, "dtype", None), "names", None) or ()


class _CalibrationField:
    """A visit's flux calibration over one CCD, in units of its mean.

    Evaluates the AST map of LSST's ``TransformBoundedField`` in a
    ``PhotoCalib``: CCD pixels to the focal plane, a Chebyshev polynomial of
    magnitudes there, and a zoom.

    Parameters
    ----------
    text : str
        The map's ``frameSet``.
    mean : float
        The ``PhotoCalib``'s ``calibrationMean``.
    """

    def __init__(self, text, mean):
        kinds = _BEGIN_RE.findall(text)
        if [k for k in kinds if k != "CmpMap"] != [
            "MatrixMap", "WinMap", "ChebyMap", "MathMap", "ZoomMap"
        ]:
            raise ValueError(f"Unsupported calibration field: {kinds}")
        kv = dict(m.groups() for m in map(_KEY_VAL_RE.match, text.splitlines()) if m)

        def value(key, default=0.0):
            return float(kv.get(key, default))

        self.matrix = np.array(
            [[value("M0"), value("M1")], [value("M2"), value("M3")]]
        )
        self.shift = np.array([value("Sft1"), value("Sft2")])
        self.scale = np.array([value("FSCL1"), value("FSCL2")])
        self.offset = np.array([value("FOFF1"), value("FOFF2")])
        self.zoom = value("Zoom", 1.0) / mean
        powers = [
            (int(value(f"PF{2 * k - 1}")), int(value(f"PF{2 * k}")))
            for k in range(1, int(value("NCF1")) + 1)
        ]
        self.coeffs = np.zeros(np.max(powers, axis=0) + 1)
        for k, (i, j) in enumerate(powers, 1):
            self.coeffs[i, j] = value(f"CF{k}")

    def __call__(self, x, y):
        """The calibration at CCD pixel ``(x, y)`` over its mean."""
        focal = self.matrix @ np.array([x, y], dtype=float) + self.shift
        mag = np.polynomial.chebyshev.chebval2d(
            *(focal * self.scale + self.offset), self.coeffs
        )
        return self.zoom * 10.0 ** (-0.4 * mag)


class _PolyMap2D:
    """Two-dimensional AST PolyMap (forward and inverse polynomials)."""

    def __init__(self, fwd_terms, inv_terms):
        self.fwd_terms = fwd_terms
        self.inv_terms = inv_terms

    @staticmethod
    def _eval(terms, x, y):
        """Evaluate 2D polynomial pair ``(c, px, py)`` on arrays ``x, y``."""
        out = []
        for coeffs, pxs, pys in terms:
            val = np.zeros_like(x, dtype=np.float64)
            max_px = int(pxs.max()) if len(pxs) else 0
            max_py = int(pys.max()) if len(pys) else 0
            xp = [np.ones_like(x, dtype=np.float64)]
            for _ in range(max_px):
                xp.append(xp[-1] * x)
            yp = [np.ones_like(y, dtype=np.float64)]
            for _ in range(max_py):
                yp.append(yp[-1] * y)
            for c, px, py in zip(coeffs, pxs, pys):
                val = val + c * xp[px] * yp[py]
            out.append(val)
        return out[0], out[1]

    def forward(self, x, y):
        """Map ``(x, y)`` forward."""
        return self._eval(self.fwd_terms, x, y)

    def inverse(self, u, v):
        """Map ``(u, v)`` backward."""
        return self._eval(self.inv_terms, u, v)


def _parse_polymap_block(lines):
    """Parse an AST ``PolyMap`` text block into ``_PolyMap2D``."""
    kv = {}
    for line in lines:
        m = _KEY_VAL_RE.match(line)
        if m:
            kv[m.group(1)] = m.group(2)

    def _build(prefix_c, prefix_p, prefix_n):
        n1 = int(kv.get(f"{prefix_n}1", 0))
        n2 = int(kv.get(f"{prefix_n}2", 0))
        terms = []
        offset = 0
        for count in (n1, n2):
            coeffs = np.empty(count, dtype=np.float64)
            pxs = np.zeros(count, dtype=np.int32)
            pys = np.zeros(count, dtype=np.int32)
            for k in range(count):
                idx = offset + k + 1
                coeffs[k] = float(kv[f"{prefix_c}{idx}"])
                pxs[k] = int(kv.get(f"{prefix_p}{2 * idx - 1}", 0))
                pys[k] = int(kv.get(f"{prefix_p}{2 * idx}", 0))
            terms.append((coeffs, pxs, pys))
            offset += count
        return terms

    return _PolyMap2D(
        _build("CF", "PF", "NCF"),
        _build("CI", "PI", "NCI"),
    )


class AstSkyWcs:
    """Pure-Python evaluator for LSST AST ``SkyWcs`` CCD FrameSets.

    Supports the standard LSST HSC single-CCD FrameSet chain:
    ``PIXELS -> PolyMap -> FOCAL -> PolyMap -> IWC -> TAN/MatrixMap -> SKY``.

    """

    def __init__(self, pix_to_focal, focal_to_iwc, rot_mat, zoom_deg):
        self.pix_to_focal = pix_to_focal
        self.focal_to_iwc = focal_to_iwc
        # rot_mat maps native pole [0, 0, 1] -> sky reference unit vector;
        # its transpose maps sky unit vector -> native frame.
        self.rot_mat = np.asarray(rot_mat, dtype=np.float64)
        self.rot_mat_inv = self.rot_mat.T
        self.zoom_deg = float(zoom_deg)

    @classmethod
    def from_ast_string(cls, text):
        """Parse an AST ``FrameSet`` string into ``AstSkyWcs``."""
        polymaps = []
        rot_mat = None
        zoom_deg = 180.0 / np.pi

        lines = text.splitlines()
        i = 0
        n = len(lines)
        while i < n:
            m = _BEGIN_RE.search(lines[i])
            if m:
                kind = m.group(1)
                if kind in ("PolyMap", "MatrixMap", "ZoomMap"):
                    depth = 1
                    block = []
                    i += 1
                    while i < n and depth > 0:
                        if _BEGIN_RE.search(lines[i]):
                            depth += 1
                        elif _END_RE.search(lines[i]):
                            depth -= 1
                            if depth == 0:
                                break
                        block.append(lines[i])
                        i += 1
                    if kind == "PolyMap":
                        polymaps.append(_parse_polymap_block(block))
                    elif kind == "MatrixMap":
                        kv = {}
                        for bl in block:
                            km = _KEY_VAL_RE.match(bl)
                            if km:
                                kv[km.group(1)] = km.group(2)
                        if "M8" in kv:
                            rot_mat = np.array(
                                [
                                    [
                                        float(kv[f"M{r * 3 + c}"])
                                        for c in range(3)
                                    ]
                                    for r in range(3)
                                ],
                                dtype=np.float64,
                            )
                    elif kind == "ZoomMap":
                        for bl in block:
                            km = _KEY_VAL_RE.match(bl)
                            if km and km.group(1) == "Zoom":
                                zoom_deg = float(km.group(2))
            i += 1

        if len(polymaps) < 2 or rot_mat is None:
            has_mat = "yes" if rot_mat is not None else "no"
            raise ValueError(
                f"Unsupported AST SkyWcs FrameSet (found {len(polymaps)} "
                f"PolyMaps, MatrixMap={has_mat})."
            )

        return cls(polymaps[0], polymaps[1], rot_mat, zoom_deg)

    def pixel_to_sky(self, x, y):
        """Transform 0-indexed CCD pixel ``(x, y)`` to ``(ra, dec)`` deg."""
        x = np.asarray(x, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        fx, fy = self.pix_to_focal.forward(x, y)
        xi_deg, eta_deg = self.focal_to_iwc.forward(fx, fy)
        xi = xi_deg / self.zoom_deg
        eta = eta_deg / self.zoom_deg
        # Gnomonic inverse (native tangent plane -> native unit sphere).
        # AST WcsMap(TAN) places native pole at (0, 0, 1) with
        # xi = sin(phi)/tan(theta), eta = -cos(phi)/tan(theta).
        r2 = xi * xi + eta * eta
        nz = 1.0 / np.sqrt(1.0 + r2)
        nx = -eta * nz
        ny = xi * nz
        # Native -> ICRS Cartesian via rot_mat
        sx = (
            self.rot_mat[0, 0] * nx
            + self.rot_mat[0, 1] * ny
            + self.rot_mat[0, 2] * nz
        )
        sy = (
            self.rot_mat[1, 0] * nx
            + self.rot_mat[1, 1] * ny
            + self.rot_mat[1, 2] * nz
        )
        sz = (
            self.rot_mat[2, 0] * nx
            + self.rot_mat[2, 1] * ny
            + self.rot_mat[2, 2] * nz
        )
        ra = np.rad2deg(np.arctan2(sy, sx)) % 360.0
        dec = np.rad2deg(np.arcsin(np.clip(sz, -1.0, 1.0)))
        return ra, dec

    def sky_to_pixel(self, ra_deg, dec_deg):
        """Transform ``(ra, dec)`` deg to 0-indexed CCD pixel ``(x, y)``."""
        ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
        dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
        cos_d = np.cos(dec)
        sx = cos_d * np.cos(ra)
        sy = cos_d * np.sin(ra)
        sz = np.sin(dec)
        # ICRS -> native Cartesian via rot_mat.T
        nx = (
            self.rot_mat_inv[0, 0] * sx
            + self.rot_mat_inv[0, 1] * sy
            + self.rot_mat_inv[0, 2] * sz
        )
        ny = (
            self.rot_mat_inv[1, 0] * sx
            + self.rot_mat_inv[1, 1] * sy
            + self.rot_mat_inv[1, 2] * sz
        )
        nz = (
            self.rot_mat_inv[2, 0] * sx
            + self.rot_mat_inv[2, 1] * sy
            + self.rot_mat_inv[2, 2] * sz
        )
        xi_deg = (ny / nz) * self.zoom_deg
        eta_deg = (-nx / nz) * self.zoom_deg
        fx, fy = self.focal_to_iwc.inverse(xi_deg, eta_deg)
        return self.pix_to_focal.inverse(fx, fy)


def _point_in_polygon(x, y, poly):
    """Test whether scalar ``(x, y)`` lies inside 2D polygon ``poly``."""
    vx = poly[:, 0]
    vy = poly[:, 1]
    n = len(vx)
    inside = False
    j = n - 1
    for i in range(n):
        yi, yj = vy[i], vy[j]
        if (yi > y) != (yj > y):
            x_int = vx[i] + (y - yi) * (vx[j] - vx[i]) / (yj - yi)
            if x < x_int:
                inside = not inside
        j = i
    return inside


def _psfex_monomials(u, v, degree):
    """Evaluate PSFEx 2D polynomial monomials in LSST/PSFEx order."""
    # PSFEx orders terms by total y-power outer, x-power inner:
    # (0,0), (1,0), ..., (d,0), (0,1), (1,1), ..., (d-1,1), ..., (0,d)
    terms = []
    for iy in range(degree + 1):
        vy = v**iy
        for ix in range(degree + 1 - iy):
            terms.append((u**ix) * vy)
    return np.array(terms, dtype=np.float64)


@dataclass
class _CcdPsfEntry:
    """Single contributing CCD inside an embedded LSST ``CoaddPsf``."""

    ccd_id: int
    weight: float
    bbox: tuple
    polygon: Optional[np.ndarray]
    wcs: AstSkyWcs
    basis: np.ndarray
    pixstep: float
    degree: int
    ctx_offset: np.ndarray
    ctx_scale: np.ndarray
    coadd_bbox: tuple
    visit: int
    flux_scale: float
    flux_field: Optional["_CalibrationField"] = None

    def covers(self, x, y):
        """Whether the CCD pixel ``(x, y)`` lies on the CCD and in its valid polygon."""
        return (
            self.bbox[0] <= x <= self.bbox[2]
            and self.bbox[1] <= y <= self.bbox[3]
            and (self.polygon is None or _point_in_polygon(x, y, self.polygon))
        )

    def render(self, x, y, dx, dy, order=3):
        """The PSF at CCD pixel ``(x, y)``, sampled at CCD offsets ``(dx, dy)`` from it.

        Not normalised.
        """
        u = (x - self.ctx_offset[0]) / self.ctx_scale[0]
        v = (y - self.ctx_offset[1]) / self.ctx_scale[1]
        model = np.tensordot(
            _psfex_monomials(u, v, self.degree), self.basis, axes=(0, 0)
        )
        ny, nx = model.shape
        return map_coordinates(
            model, [ny // 2 + dy / self.pixstep, nx // 2 + dx / self.pixstep],
            order=order, mode="constant", cval=0.0,
        )


_WCS_HEADER_KEYS = (
    "WCSAXES",
    "CTYPE1",
    "CTYPE2",
    "CRPIX1",
    "CRPIX2",
    "CRVAL1",
    "CRVAL2",
    "CD1_1",
    "CD1_2",
    "CD2_1",
    "CD2_2",
    "CDELT1",
    "CDELT2",
    "PC1_1",
    "PC1_2",
    "PC2_1",
    "PC2_2",
    "RADESYS",
    "CUNIT1",
    "CUNIT2",
)


def _fitsio_header_to_astropy(raw_hdr):
    """Convert a ``fitsio.FITSHDR`` to an ``astropy.io.fits.Header``."""
    hdr = fits.Header()
    for rec in raw_hdr.records():
        name = rec.get("name", "")
        if not name or name in ("COMMENT", "HISTORY"):
            continue
        try:
            hdr[name] = rec["value"]
        except Exception:
            continue
    return hdr


def _build_wcs_header(h1):
    """Build a clean 2D FITS WCS header from an HSC IMAGE header."""
    wcs_hdr = fits.Header()
    for key in _WCS_HEADER_KEYS:
        if key in h1:
            wcs_hdr[key] = h1[key]
    wcs_hdr["NAXIS"] = 2
    wcs_hdr["NAXIS1"] = int(h1.get("ZNAXIS1", h1.get("NAXIS1", 0)))
    wcs_hdr["NAXIS2"] = int(h1.get("ZNAXIS2", h1.get("NAXIS2", 0)))
    return wcs_hdr


def _needed_archive_hdus(h0, ar_hdu, idx, read_tab1):
    """Return the set of archive HDU indices required for ``PSF_ID``."""
    psf_id = int(h0["PSF_ID"])
    psf_rows = idx[idx["id"] == psf_id]
    needed = {ar_hdu + int(r["cat.archive"]) for r in psf_rows}
    tab1_r = psf_rows[psf_rows["cat.persistable"] == 1][0]
    r0, nr = int(tab1_r["row0"]), int(tab1_r["nrows"])
    tab1 = read_tab1(ar_hdu + int(tab1_r["cat.archive"]), r0, nr)
    col_names = (
        tab1.columns.names if hasattr(tab1, "columns") else tab1.dtype.names
    )
    ref_ids = {
        int(v)
        for col in ("wcs", "psf", "validPolygon", "photoCalib")
        if col in col_names
        for v in tab1[col]
        if int(v) > 0
    }
    for key in ("FILTER_ID", "PHOTOCALIB_ID"):
        if h0.get(key) is not None:
            ref_ids.add(int(h0[key]))
    for r in idx[np.isin(idx["id"], list(ref_ids))]:
        needed.add(ar_hdu + int(r["cat.archive"]))
    for r in idx:
        if _text(r["name"]) == "TransformBoundedField":
            needed.add(ar_hdu + int(r["cat.archive"]))
    return sorted(needed)


def _text(value):
    """A FITS string as ``str``."""
    return value.decode("ascii") if isinstance(value, bytes) else str(value)


def _read_fits_table_and_headers(path):
    """Read primary/image headers and archive HDUs using fitsio or astropy."""
    if fitsio is not None:
        with fitsio.FITS(path, "r") as f:
            h0 = dict(f[0].read_header())
            h1 = _fitsio_header_to_astropy(f[1].read_header())
            ar_hdu = int(h0["AR_HDU"]) - 1
            idx = f[ar_hdu].read()
            needed = _needed_archive_hdus(
                h0, ar_hdu, idx, lambda h, r0, nr: f[h].read()[r0 : r0 + nr]
            )
            tables = {h: f[h].read() for h in needed}
            return h0, h1, ar_hdu, idx, tables

    with fits.open(path, memmap=True) as hdul:
        h0 = dict(hdul[0].header)
        h1 = hdul[1].header.copy()
        ar_hdu = int(h0["AR_HDU"]) - 1
        idx = np.array(hdul[ar_hdu].data)
        needed = _needed_archive_hdus(
            h0, ar_hdu, idx, lambda h, r0, nr: hdul[h].data[r0 : r0 + nr]
        )
        tables = {}
        for h in needed:
            raw_tab = hdul[h].data
            cols = raw_tab.columns.names
            if len(cols) == 1 and str(raw_tab.columns[0].format).startswith(
                ("Q", "P", "1Q", "1P")
            ):
                tables[h] = [
                    (bytes(raw_tab[cols[0]][k]),) for k in range(len(raw_tab))
                ]
            elif "frameSet" in cols:
                tables[h] = {
                    "frameSet": [np.array(s) for s in raw_tab["frameSet"]]
                }
            else:
                tables[h] = np.array(raw_tab)
        return h0, h1, ar_hdu, idx, tables


class HscCoaddPsf:
    """Pure-Python evaluator for LSST's embedded ``CoaddPsf`` archive.

    Decodes the per-CCD ``PsfexPsf`` basis cubes, AST ``SkyWcs`` transforms,
    valid polygons, and coadd weights directly from an HSC coadd FITS file
    (WHIGS ``g`` or WISHES ``z``) and evaluates the exact weight-averaged
    warped PSF at arbitrary coadd pixel coordinates.

    Parameters
    ----------
    path : str or os.PathLike
        Path to an HSC coadd FITS file containing ``AR_HDU`` and ``PSF_ID``.
    warp_order : int, optional
        Spline interpolation order for CCD-to-coadd warping (default 3).

    """

    def __init__(self, path, warp_order=3):
        self.path = os.fspath(path)
        self.warp_order = int(warp_order)
        h0, h1, ar_hdu, idx, tables = _read_fits_table_and_headers(self.path)

        wcs_hdr = _build_wcs_header(h1)
        self.wcs = WCS(wcs_hdr)
        self.shape = (wcs_hdr["NAXIS2"], wcs_hdr["NAXIS1"])
        self.ltv = (float(h1.get("LTV1", 0.0)), float(h1.get("LTV2", 0.0)))

        # Index archive rows by id -> (cat.persistable, hdu, row0, nrows)
        by_id = {}
        for r in idx:
            aid = int(r["id"])
            entry = (
                int(r["cat.persistable"]),
                ar_hdu + int(r["cat.archive"]),
                int(r["row0"]),
                int(r["nrows"]),
            )
            by_id.setdefault(aid, []).append(entry)

        # Optional filter label (LSST FilterLabel archive table or HDU0 FILTER)
        self.band = None
        filt_id = h0.get("FILTER_ID")
        if filt_id is not None and int(filt_id) in by_id:
            _, fhdu, frow0, _ = by_id[int(filt_id)][0]
            ftab = tables[fhdu]
            if "band" in ftab.dtype.names:
                val = ftab["band"][frow0]
                if isinstance(val, bytes):
                    val = val.decode("ascii", errors="ignore")
                self.band = str(val).strip() or None
        if self.band is None and "FILTER" in h0:
            val = str(h0["FILTER"]).strip()
            self.band = val or None

        psf_id = int(h0["PSF_ID"])
        psf_parts = {p: (h, r0, nr) for p, h, r0, nr in by_id[psf_id]}
        meta_hdu, meta_r0, _ = psf_parts[0]
        meta_row = tables[meta_hdu][meta_r0]
        wk = meta_row["warpingkernelname"]
        if isinstance(wk, bytes):
            wk = wk.decode("ascii", errors="ignore")
        self.warping_kernel = str(wk).strip()

        inp_hdu, inp_r0, inp_nr = psf_parts[1]
        inp_tab = tables[inp_hdu][inp_r0 : inp_r0 + inp_nr]

        def calibration(archive_id):
            """nJy per count of a ``PhotoCalib``, 1 without one."""
            if int(archive_id or 0) not in by_id:
                return 1.0
            _, chdu, cr0, _ = by_id[int(archive_id)][0]
            return float(tables[chdu]["calibrationMean"][cr0])

        def calibration_field(archive_id):
            """The ``PhotoCalib`` over the CCD in units of its mean, ``None`` if constant."""
            _, chdu, cr0, _ = by_id[int(archive_id)][0]
            field_id = int(tables[chdu]["field"][cr0])
            _, fhdu, fr0, _ = by_id[field_id][0]
            if "frameSet" not in _columns(tables.get(fhdu)):
                return None
            return _CalibrationField(
                bytes(tables[fhdu]["frameSet"][fr0]).decode("ascii", errors="replace"),
                float(tables[chdu]["calibrationMean"][cr0]),
            )

        coadd_calib = calibration(h0.get("PHOTOCALIB_ID"))
        has_calib = "photoCalib" in inp_tab.dtype.names

        self.entries = []
        wcs_cache = {}
        poly_cache = {}

        for row in inp_tab:
            wt = float(row["weight"])
            if not np.isfinite(wt) or wt <= 0.0:
                continue
            wcs_id = int(row["wcs"])
            psf_ref = int(row["psf"])
            has_poly = "validPolygon" in inp_tab.dtype.names
            poly_id = int(row["validPolygon"]) if has_poly else 0
            if wcs_id <= 0 or psf_ref <= 0:
                continue

            if wcs_id not in wcs_cache:
                _, whdu, wr0, _ = by_id[wcs_id][0]
                raw = bytes(tables[whdu][wr0][0]).decode(
                    "ascii", errors="replace"
                )
                wcs_cache[wcs_id] = AstSkyWcs.from_ast_string(raw)
            ccd_wcs = wcs_cache[wcs_id]

            polygon = None
            if poly_id > 0 and poly_id in by_id:
                if poly_id not in poly_cache:
                    _, phdu, pr0, pnr = by_id[poly_id][0]
                    ptab = tables[phdu][pr0 : pr0 + pnr]
                    poly_cache[poly_id] = np.column_stack(
                        (
                            np.asarray(ptab["vertices_x"], dtype=np.float64),
                            np.asarray(ptab["vertices_y"], dtype=np.float64),
                        )
                    )
                polygon = poly_cache[poly_id]

            p_parts = {p: (h, r0, nr) for p, h, r0, nr in by_id[psf_ref]}
            p0_hdu, p0_r0, _ = p_parts[0]
            p1_hdu, p1_r0, _ = p_parts[1]
            p0_row = tables[p0_hdu][p0_r0]
            p1_row = tables[p1_hdu][p1_r0]

            pixstep = float(p0_row["_pixstep"])
            size = np.asarray(p1_row["_size"], dtype=int)
            nx, ny, ncomp = int(size[0]), int(size[1]), int(size[2])
            comp_flat = np.asarray(p1_row["_comp"], dtype=np.float64)
            basis = comp_flat[: ncomp * ny * nx].reshape(ncomp, ny, nx)
            degree = int(p1_row["degree"])
            ctx_offset = np.asarray(p1_row["_context_first"], dtype=np.float64)
            ctx_scale = np.asarray(p1_row["_context_second"], dtype=np.float64)

            bbox = (
                float(row["bbox_min_x"]),
                float(row["bbox_min_y"]),
                float(row["bbox_max_x"]),
                float(row["bbox_max_y"]),
            )
            # Project CCD boundary into coadd pixels for fast spatial culling
            if polygon is not None and len(polygon) >= 3:
                bx, by = polygon[:, 0], polygon[:, 1]
            else:
                bx = np.array([bbox[0], bbox[2], bbox[2], bbox[0]])
                by = np.array([bbox[1], bbox[1], bbox[3], bbox[3]])
            bra, bdec = ccd_wcs.pixel_to_sky(bx, by)
            cx, cy = self.wcs.all_world2pix(bra, bdec, 0)
            margin = 4.0
            coadd_bbox = (
                float(np.min(cx) - margin),
                float(np.max(cx) + margin),
                float(np.min(cy) - margin),
                float(np.max(cy) + margin),
            )

            det_val = int(row["detector"])
            if det_val == 0 and "id" in inp_tab.dtype.names:
                raw_id = int(row["id"])
                if raw_id >= 200:
                    det_val = raw_id % 200

            self.entries.append(
                _CcdPsfEntry(
                    ccd_id=det_val,
                    weight=wt,
                    bbox=bbox,
                    polygon=polygon,
                    wcs=ccd_wcs,
                    basis=basis,
                    pixstep=pixstep,
                    degree=degree,
                    ctx_offset=ctx_offset,
                    ctx_scale=ctx_scale,
                    coadd_bbox=coadd_bbox,
                    visit=int(row["id"]) // 200 if "id" in inp_tab.dtype.names else 0,
                    flux_scale=(
                        calibration(row["photoCalib"]) / coadd_calib
                        if has_calib else 1.0
                    ),
                    flux_field=(
                        calibration_field(row["photoCalib"])
                        if has_calib and int(row["photoCalib"]) in by_id else None
                    ),
                )
            )

    @property
    def n_ccds(self):
        """Number of contributing single-epoch CCD entries."""
        return len(self.entries)

    def _coadd_to_sky(self, x, y):
        """Convert 0-indexed coadd pixel ``(x, y)`` to ``(ra, dec)`` deg."""
        ra, dec = self.wcs.all_pix2world(x, y, 0)
        return float(ra), float(dec)

    def evaluate(
        self,
        x,
        y,
        stamp_size=51,
        offset=(0.0, 0.0),
        return_contributors=False,
    ):
        """Evaluate the Native ``CoaddPsf`` at One Coadd Pixel Position.

        Parameters
        ----------
        x, y : float
            0-indexed coadd pixel coordinates ``(col, row)``.
        stamp_size : int, optional
            Odd output stamp side length in coadd pixels (default 51).
        offset : tuple of (float, float), optional
            Sub-pixel ``(dx, dy)`` offset of the PSF centre from the stamp
            centre ``stamp_size // 2``, in coadd pixels ``(col, row)``.
        return_contributors : bool, optional
            If ``True``, also return ``(ccd_id, weight, x_ccd, y_ccd)`` tuples
            for every contributing CCD.

        Returns
        -------
        stamp : numpy.ndarray or None
            Unit-sum ``(stamp_size, stamp_size)`` float64 PSF stamp, or
            ``None`` if no valid contributing CCD covers ``(x, y)``.
        contributors : list of tuple, optional
            Returned only when ``return_contributors=True``.

        """
        x = float(x)
        y = float(y)
        stamp_size = int(stamp_size)
        if stamp_size % 2 == 0 or stamp_size < 3:
            raise ValueError(
                f"stamp_size must be an odd integer >= 3, got {stamp_size}"
            )

        # Quick spatial cull in coadd pixel coordinates
        candidates = [
            e
            for e in self.entries
            if e.coadd_bbox[0] <= x <= e.coadd_bbox[1]
            and e.coadd_bbox[2] <= y <= e.coadd_bbox[3]
        ]
        if not candidates:
            return (None, []) if return_contributors else None

        eps = 0.5
        xs_fd = np.array([x, x + eps, x - eps, x, x], dtype=np.float64)
        ys_fd = np.array([y, y, y, y + eps, y - eps], dtype=np.float64)
        ras_fd, decs_fd = self.wcs.all_pix2world(xs_fd, ys_fd, 0)

        half = stamp_size // 2
        ox = np.arange(stamp_size, dtype=np.float64) - half - float(offset[0])
        oy = np.arange(stamp_size, dtype=np.float64) - half - float(offset[1])
        gx, gy = np.meshgrid(ox, oy)

        accum = np.zeros((stamp_size, stamp_size), dtype=np.float64)
        wsum = 0.0
        contributors = []

        for entry in candidates:
            xc_arr, yc_arr = entry.wcs.sky_to_pixel(ras_fd, decs_fd)
            xc, yc = float(xc_arr[0]), float(yc_arr[0])
            if not entry.covers(xc, yc):
                continue

            # Local Jacobian d(x_ccd, y_ccd) / d(x_coadd, y_coadd)
            dxc_dx = (xc_arr[1] - xc_arr[2]) / (2.0 * eps)
            dyc_dx = (yc_arr[1] - yc_arr[2]) / (2.0 * eps)
            dxc_dy = (xc_arr[3] - xc_arr[4]) / (2.0 * eps)
            dyc_dy = (yc_arr[3] - yc_arr[4]) / (2.0 * eps)

            warped = entry.render(
                xc, yc, dxc_dx * gx + dxc_dy * gy, dyc_dx * gx + dyc_dy * gy,
                order=self.warp_order,
            )
            flux = float(np.sum(warped))
            if not np.isfinite(flux) or flux <= 0.0:
                continue

            accum += entry.weight * (warped / flux)
            wsum += entry.weight
            if return_contributors:
                contributors.append((entry.ccd_id, entry.weight, xc, yc))

        if wsum <= 0.0:
            return (None, []) if return_contributors else None

        stamp = accum / wsum
        total = float(np.sum(stamp))
        if total > 0.0:
            stamp /= total
        return (stamp, contributors) if return_contributors else stamp

    def evaluate_batch(self, xs, ys, stamp_size=51, offsets=None):
        """Evaluate ``CoaddPsf`` at an Array of Coadd Pixel Coordinates.

        Parameters
        ----------
        xs, ys : array-like
            0-indexed coadd pixel coordinates of length ``N``.
        stamp_size : int, optional
            Odd output stamp side length (default 51).
        offsets : numpy.ndarray, optional
            ``(N, 2)`` sub-pixel ``(dx, dy)`` offsets in coadd ``(col, row)``
            pixels. Defaults to centred stamps.

        Returns
        -------
        stamps : numpy.ndarray
            ``(N, stamp_size, stamp_size)`` float64 stamps (zero if invalid).
        valid : numpy.ndarray
            ``(N,)`` boolean array indicating positions with valid PSFs.

        """
        xs = np.asarray(xs, dtype=np.float64)
        ys = np.asarray(ys, dtype=np.float64)
        n = len(xs)
        stamps = np.zeros((n, stamp_size, stamp_size), dtype=np.float64)
        valid = np.zeros(n, dtype=bool)
        if offsets is None:
            offs = np.zeros((n, 2), dtype=np.float64)
        else:
            offs = np.asarray(offsets, dtype=np.float64)

        for i in range(n):
            s = self.evaluate(
                xs[i],
                ys[i],
                stamp_size=stamp_size,
                offset=(offs[i, 0], offs[i, 1]),
            )
            if s is not None:
                stamps[i] = s
                valid[i] = True
        return stamps, valid


def slice_stamps(image, positions_rc, rad, corner=(0, 0)):
    """Extract ``(2*rad+1)`` stamps with zero padding at image edges.

    Uses the same ``round`` centring convention as
    ``vignetmaker.get_stamps`` (``int_pos = round(pos)``,
    ``offsets = pos - int_pos``) without copying the full coadd array.
    ``image`` begins at pixel ``corner`` of the frame the positions are in.
    """
    rad = int(rad)
    size = 2 * rad + 1
    ny, nx = image.shape
    pos = np.asarray(positions_rc, dtype=np.float64)
    int_pos = np.round(pos).astype(int)
    offsets = pos - int_pos
    stamps = np.zeros((len(pos), size, size), dtype=image.dtype)
    for k, (row, col) in enumerate(int_pos):
        r0, c0 = row - rad - corner[0], col - rad - corner[1]
        r1, c1 = r0 + size, c0 + size
        sr0, sr1 = max(r0, 0), min(r1, ny)
        sc0, sc1 = max(c0, 0), min(c1, nx)
        if sr0 < sr1 and sc0 < sc1:
            stamps[k, sr0 - r0 : sr1 - r0, sc0 - c0 : sc1 - c0] = image[
                sr0:sr1, sc0:sc1
            ]
    return stamps, int_pos, offsets


class HscCoadd:
    """Unified Reader for HSC Coadd Images, Masks, Variances, and ``CoaddPsf``.

    Provides lazy loading of the coadd planes and embedded ``HscCoaddPsf``,
    ShapePipe-consistent stamp extraction with optional per-tile astrometric
    alignment, and export into ShapePipe's ``ngmix`` ``SqliteDict`` contract.

    Parameters
    ----------
    path : str or os.PathLike
        Path to an HSC coadd FITS file (WHIGS ``g`` or WISHES ``z``).
    warp_order : int, optional
        Spline interpolation order passed to :class:`HscCoaddPsf` (default 3).

    """

    def __init__(self, path, warp_order=3):
        self.path = os.fspath(path)
        self._warp_order = int(warp_order)
        self._psf = None
        self._image = None
        self._mask = None
        self._variance = None
        # Pixel (row, col) of the coadd where the planes in memory begin.
        self._corner = (0, 0)

        if fitsio is not None:
            with fitsio.FITS(self.path, "r") as f:
                self._h0 = dict(f[0].read_header())
                self._h1 = _fitsio_header_to_astropy(f[1].read_header())
                h2_raw = f[2].read_header()
                self.mask_bits = {
                    rec["name"][3:]: int(rec["value"])
                    for rec in h2_raw.records()
                    if rec.get("name", "").startswith("MP_")
                }
        else:
            with fits.open(self.path, memmap=True) as hdul:
                self._h0 = dict(hdul[0].header)
                self._h1 = hdul[1].header.copy()
                self.mask_bits = {
                    k[3:]: int(v)
                    for k, v in hdul[2].header.items()
                    if k.startswith("MP_")
                }

        wcs_hdr = _build_wcs_header(self._h1)
        self.wcs = WCS(wcs_hdr)
        self.wcs_header = wcs_hdr
        self.shape = (wcs_hdr["NAXIS2"], wcs_hdr["NAXIS1"])
        self.variance_scale = float(self._h0.get("VARIANCE_SCALE", 1.0))

    @property
    def band(self):
        """Filter band name from HDU 0 or embedded ``FilterLabel``."""
        if "FILTER" in self._h0:
            val = str(self._h0["FILTER"]).strip()
            if val:
                return val
        return self.psf.band

    def _read_plane(self, hdu_index, dtype):
        if fitsio is not None:
            with fitsio.FITS(self.path, "r") as f:
                return np.asarray(f[hdu_index].read(), dtype=dtype)
        with fits.open(self.path, memmap=False) as hdul:
            return np.asarray(hdul[hdu_index].data, dtype=dtype)

    @property
    def image(self):
        """2D float32 coadd science image."""
        if self._image is None:
            self._image = self._read_plane(1, np.float32)
        return self._image

    @property
    def mask(self):
        """2D int32 LSST bitmask plane."""
        if self._mask is None:
            self._mask = self._read_plane(2, np.int32)
        return self._mask

    @property
    def variance(self):
        """2D float32 coadd variance plane."""
        if self._variance is None:
            self._variance = self._read_plane(3, np.float32)
        return self._variance

    @property
    def psf(self):
        """Lazily loaded :class:`HscCoaddPsf` instance."""
        if self._psf is None:
            self._psf = HscCoaddPsf(self.path, warp_order=self._warp_order)
        return self._psf

    def bad_bitmask(self, bad_mask_planes=DEFAULT_BAD_MASK_PLANES):
        """Compute integer bitmask combining ``bad_mask_planes``."""
        bits = 0
        for name in bad_mask_planes:
            if name in self.mask_bits:
                bits |= 1 << self.mask_bits[name]
        return bits

    def crop(self, ra_deg, dec_deg, reach):
        """Keep in memory only the pixels within ``reach`` of the box that these positions span."""
        x, y = self.wcs.all_world2pix(ra_deg, dec_deg, 0)
        (r0, r1), (c0, c1) = (
            np.clip([np.floor(p.min()) - reach, np.ceil(p.max()) + reach + 1], 0, n)
            .astype(int)
            for p, n in zip((y, x), self.shape)
        )
        self._image, self._mask, self._variance = (
            plane[r0:r1, c0:c1].copy()
            for plane in (self.image, self.mask, self.variance)
        )
        self._corner = (r0, c0)

    def extract_stamps(
        self,
        ra_deg,
        dec_deg,
        stamp_size=51,
        astrometric_offset=None,
        bad_mask_planes=DEFAULT_BAD_MASK_PLANES,
        eval_psf=True,
    ):
        """Extract Aligned Image, Weight, Flag, and Native ``CoaddPsf`` Stamps.

        Uses ShapePipe's :func:`vignetmaker.get_stamps` rounding so every
        postage stamp and its ``CoaddPsf`` share the exact same sub-pixel
        phase and centroid offset.

        Parameters
        ----------
        ra_deg, dec_deg : array-like
            Object sky coordinates in degrees (e.g. CFIS r-band detections).
        stamp_size : int, optional
            Odd stamp side length in coadd pixels (default 51).
        astrometric_offset : AstrometricOffset or tuple, optional
            Optional per-tile ``(dra_arcsec, ddec_arcsec)`` shift (HSC minus
            reference) applied before projecting to coadd pixels.
        bad_mask_planes : sequence of str, optional
            LSST mask planes treated as bad pixels.
        eval_psf : bool, optional
            If ``True`` (default), evaluate the native ``CoaddPsf`` at every
            in-bounds position with matched sub-pixel phase.

        Returns
        -------
        HscStampBundle
            Extracted stamps, rounding bookkeeping, and validity mask.

        """
        stamp_size = int(stamp_size)
        if stamp_size % 2 == 0 or stamp_size < 3:
            raise ValueError(
                f"stamp_size must be odd and >= 3, got {stamp_size}"
            )
        rad = stamp_size // 2

        ra = np.asarray(ra_deg, dtype=np.float64)
        dec = np.asarray(dec_deg, dtype=np.float64)
        if astrometric_offset is not None:
            ra, dec = apply_astrometric_offset(ra, dec, astrometric_offset)

        x_pix, y_pix = self.wcs.all_world2pix(ra, dec, 0)
        pixel_pos = np.column_stack((x_pix, y_pix))
        n = len(ra)

        ny, nx = self.shape
        int_y = np.round(y_pix).astype(int)
        int_x = np.round(x_pix).astype(int)
        in_bounds = (
            np.isfinite(x_pix)
            & np.isfinite(y_pix)
            & (int_y >= 0)
            & (int_y < ny)
            & (int_x >= 0)
            & (int_x < nx)
        )

        img_stamps = np.zeros((n, stamp_size, stamp_size), dtype=np.float32)
        wt_stamps = np.zeros((n, stamp_size, stamp_size), dtype=np.float32)
        flg_stamps = np.ones((n, stamp_size, stamp_size), dtype=np.int32)
        mask_stamps = np.zeros((n, stamp_size, stamp_size), dtype=np.int32)
        psf_stamps = (
            np.zeros((n, stamp_size, stamp_size), dtype=np.float64)
            if eval_psf
            else None
        )
        int_pos = np.zeros((n, 2), dtype=int)
        offsets = np.zeros((n, 2), dtype=np.float64)
        valid = np.zeros(n, dtype=bool)

        if not np.any(in_bounds):
            return HscStampBundle(
                image=img_stamps,
                weight=wt_stamps,
                flag=flg_stamps,
                mask=mask_stamps,
                psf=psf_stamps,
                int_pos=int_pos,
                offsets=offsets,
                pixel_pos=pixel_pos,
                valid=valid,
            )

        idx = np.where(in_bounds)[0]
        pos_rc = np.column_stack((y_pix[idx], x_pix[idx]))
        (im_v, ip_rc, off_rc), (mask_v, _, _), (var_v, _, _) = (
            slice_stamps(plane, pos_rc, rad, self._corner)
            for plane in (self.image, self.mask, self.variance)
        )

        # Inverse variance, 0 on flagged pixels: masked, not finite, or
        # beyond the coadd, where the variance is 0.
        bad_bits = mask_v & self.bad_bitmask(bad_mask_planes)
        good = (
            (bad_bits == 0) & np.isfinite(im_v) & np.isfinite(var_v) & (var_v > 0)
        )
        img_stamps[idx] = np.where(np.isfinite(im_v), im_v, 0.0)
        wt_stamps[idx] = np.divide(
            1.0, var_v, out=np.zeros_like(var_v), where=good
        )
        flg_stamps[idx] = np.where(good, 0, bad_bits | 1)
        mask_stamps[idx] = mask_v
        int_pos[idx] = ip_rc
        offsets[idx] = off_rc
        valid[idx] = True

        if eval_psf:
            # Convert [row, col] offsets to (dx, dy) = (col, row) for CoaddPsf
            off_xy = off_rc[:, ::-1]
            psfs, psf_ok = self.psf.evaluate_batch(
                x_pix[idx], y_pix[idx], stamp_size=stamp_size, offsets=off_xy
            )
            psf_stamps[idx] = psfs
            valid[idx] &= psf_ok

        return HscStampBundle(
            image=img_stamps,
            weight=wt_stamps,
            flag=flg_stamps,
            mask=mask_stamps,
            psf=psf_stamps,
            int_pos=int_pos,
            offsets=offsets,
            pixel_pos=pixel_pos,
            valid=valid,
        )

    def export_ngmix_sqlite(
        self,
        bundle,
        obj_ids,
        output_dir,
        tile_id,
        epoch_name="hsc_coadd",
        ccd_id=100,
    ):
        """Export :class:`HscStampBundle` to ShapePipe's ``ngmix`` SQLite.

        Writes ``image``, ``weight``, ``flag``, ``galaxy_psf``, and
        ``log_exp_headers`` ``SqliteDict`` stores matching the exact schema
        read by :class:`shapepipe.modules.ngmix_package.ngmix.Ngmix`.

        Parameters
        ----------
        bundle : HscStampBundle
            Stamps and PSFs returned by :meth:`extract_stamps`.
        obj_ids : array-like
            Integer catalogue ``NUMBER`` IDs matching ``bundle`` rows.
        output_dir : str or os.PathLike
            Directory where the five ``.sqlite`` files are written.
        tile_id : str
            Tile suffix (for example ``"189-282"``).
        epoch_name : str, optional
            Epoch key prefix; must not contain ``"-"`` because ``ngmix``
            splits ``"<epoch_name>-<ccd_id>"`` on hyphens
            (default ``"hsc_coadd"``).
        ccd_id : int, optional
            Synthetic CCD index for the coadd epoch (default ``100``, outside
            MegaCam's flipped CCD range so ``Ngmix.MegaCamFlip`` leaves coadd
            overlays unrotated).

        Returns
        -------
        dict
            Mapping ``{"image", "weight", "flag", "galaxy_psf",
            "log_exp_headers"}`` to the written file paths.

        """
        if bundle.psf is None:
            raise ValueError(
                "bundle.psf is None; call extract_stamps(eval_psf=True)."
            )
        if "-" in epoch_name:
            raise ValueError(
                f"epoch_name must not contain '-': got {epoch_name!r}"
            )

        os.makedirs(output_dir, exist_ok=True)
        paths = {
            "image": os.path.join(output_dir, f"image-{tile_id}.sqlite"),
            "weight": os.path.join(output_dir, f"weight-{tile_id}.sqlite"),
            "flag": os.path.join(output_dir, f"flag-{tile_id}.sqlite"),
            "galaxy_psf": os.path.join(
                output_dir, f"galaxy_psf-{tile_id}.sqlite"
            ),
            "log_exp_headers": os.path.join(
                output_dir, f"log_exp_headers-{tile_id}.sqlite"
            ),
        }
        key = f"{epoch_name}-{int(ccd_id)}"

        hdr = self.wcs_header.copy()
        hdr["FSCALE"] = 1.0

        with SqliteDict(paths["log_exp_headers"], autocommit=True) as f_wcs:
            f_wcs[epoch_name] = {
                int(ccd_id): {"WCS": self.wcs, "header": hdr.tostring()}
            }

        with (
            SqliteDict(paths["image"]) as d_im,
            SqliteDict(paths["weight"]) as d_wt,
            SqliteDict(paths["flag"]) as d_fl,
            SqliteDict(paths["galaxy_psf"]) as d_psf,
        ):
            for i, oid in enumerate(obj_ids):
                oid_key = str(int(oid))
                if not bundle.valid[i]:
                    d_im[oid_key] = "empty"
                    d_wt[oid_key] = "empty"
                    d_fl[oid_key] = "empty"
                    d_psf[oid_key] = "empty"
                    continue
                meta = {
                    "OFFSET": bundle.offsets[i],
                    "INT_POS": bundle.int_pos[i],
                }
                d_im[oid_key] = {key: {"VIGNET": bundle.image[i], **meta}}
                d_wt[oid_key] = {key: {"VIGNET": bundle.weight[i], **meta}}
                d_fl[oid_key] = {key: {"VIGNET": bundle.flag[i], **meta}}
                d_psf[oid_key] = {key: {"VIGNET": bundle.psf[i]}}
            d_im.commit()
            d_wt.commit()
            d_fl.commit()
            d_psf.commit()

        return paths


class HscVisits:
    """The single visits of an HSC coadd, as stamps on each CCD's own pixels.

    The coadd's tables give every visit's WCS, PSF, valid polygon and flux
    calibration, which are later than the CCD images' own; the pixels are those of the archive's calibrated CCD images,
    ``CORR-<visit>-<ccd>.fits``. Each CCD takes the coadd's sky level
    (:func:`_match_sky`), and its noise is the scatter of its blank pixels.
    Only the part of a CCD around the positions is kept in memory.

    Parameters
    ----------
    coadd : HscCoadd
        With its whole image and mask, not cropped.
    directory : str
        Folder of the calibrated CCD images. A CCD that is not there is left
        out and listed in ``missing``.
    ra, dec : array-like
        Sky positions [deg] between which stamps will be asked for.
    reach : int, optional
        Pixels kept around the box they span.
    """

    def __init__(self, coadd, directory, ra, dec, reach=150):
        self.ccds, self.missing = [], []
        x, y = coadd.wcs.all_world2pix(ra, dec, 0)
        for entry in coadd.psf.entries:
            x0, x1, y0, y1 = entry.coadd_bbox
            if (x0 > x.max() + reach or x1 < x.min() - reach
                    or y0 > y.max() + reach or y1 < y.min() - reach):
                continue
            path = f"{directory}/CORR-{entry.visit:07d}-{entry.ccd_id:03d}.fits"
            if not os.path.exists(path):
                self.missing.append((entry.visit, entry.ccd_id))
                continue
            ccd = self._read(coadd, entry, path, ra, dec, reach)
            if ccd is not None:
                self.ccds.append(ccd)

    @staticmethod
    def _read(coadd, entry, path, ra, dec, reach):
        """``(entry, name, corner, planes)`` of one CCD, or ``None`` away from the box."""
        x, y = entry.wcs.sky_to_pixel(
            *np.meshgrid([np.min(ra), np.max(ra)], [np.min(dec), np.max(dec)])
        )
        image = HscCoadd(path)
        (r0, r1), (c0, c1) = (
            np.clip([np.floor(p.min()) - reach, np.ceil(p.max()) + reach + 1], 0, n)
            .astype(int)
            for p, n in zip((y, x), image.shape)
        )
        if r1 <= r0 or c1 <= c0:
            return None
        pixels, mask, variance = image.image, image.mask, image.variance
        ray = mask & image.bad_bitmask(("CR",)) != 0
        good = (
            (mask & image.bad_bitmask((*DEFAULT_BAD_MASK_PLANES, "INTRP")) == 0)
            & ~ray & np.isfinite(pixels) & np.isfinite(variance) & (variance > 0)
        )
        detected = mask & image.bad_bitmask(("DETECTED",)) != 0
        gal = np.where(np.isfinite(pixels), pixels, 0) * entry.flux_scale
        sky, noise = _match_sky(coadd, entry, gal, variance, good & ~detected)
        weight = np.divide(
            (entry.flux_scale * noise) ** -2, variance,
            out=np.zeros_like(variance), where=good,
        )
        planes = dict(
            gal=gal - sky,
            weight=weight,
            flag=np.where(ray, COSMIC_RAY, ~good).astype(np.uint8),
            detected=detected,
        )
        planes = {k: p[r0:r1, c0:c1].copy() for k, p in planes.items()}
        return entry, f"{entry.visit}-{entry.ccd_id}", (r0, c0), planes

    def stamps(self, ra, dec, stamp_size, noise=None):
        """Each position's list of z stamp dicts, one per visit that covers it.

        Every pixel's inverse variance is the stamp's median over clean sky.
        A visit with no clean pixel is left out.
        """
        ra, dec = np.asarray(ra, dtype=float), np.asarray(dec, dtype=float)
        rad = stamp_size // 2
        gx, gy = np.meshgrid(*2 * [np.arange(stamp_size, dtype=float) - rad])
        out = [[] for _ in ra]
        for entry, name, corner, planes in self.ccds:
            x, y = entry.wcs.sky_to_pixel(ra, dec)
            on = [k for k in range(len(ra)) if entry.covers(x[k], y[k])]
            if not on:
                continue
            pos = np.column_stack([y[on], x[on]])
            cuts = {k: slice_stamps(p, pos, rad, corner) for k, p in planes.items()}
            _, int_pos, offsets = cuts["gal"]
            for i, k in enumerate(on):
                weight = cuts["weight"][0][i]
                defect = weight <= 0
                if defect.all():
                    continue
                flag = cuts["flag"][0][i].astype(np.int32)
                psf = entry.render(
                    x[k], y[k], gx - offsets[i, 1], gy - offsets[i, 0]
                )
                psf /= psf.sum()
                jac = _sky_jacobian(entry.wcs, x[k], y[k])
                scale = entry.flux_field(x[k], y[k]) if entry.flux_field else 1.0
                sky = ~defect & ~cuts["detected"][0][i]
                out[k].append(dict(
                    gal=cuts["gal"][0][i].astype(np.float64) * scale,
                    weight=np.where(
                        defect, 0.0,
                        np.median(weight[sky if sky.any() else ~defect]) / scale**2,
                    ),
                    # Off the CCD the weight is 0 and the flag was never set.
                    flag=np.where(defect & (flag == 0), 1, flag),
                    psf=psf,
                    wcs=galsim.JacobianWCS(*jac.ravel()),
                    offset=offsets[i],
                    psf_offset=offsets[i],
                    unit_noise=(
                        None if noise is None else noise(name, *int_pos[i])
                    ),
                    psf_wrong=np.zeros(psf.shape, dtype=bool),
                ))
        return out


def _match_sky(coadd, entry, gal, variance, blank):
    """The sky a CCD has above its coadd's, and its noise over the variance plane's.

    The sky of a single visit was measured with only the objects it detects
    masked, so it holds the light of fainter ones and comes out too high. Its
    difference from the coadd's is the median of CCD minus coadd in cells of
    ``SKY_CELL`` pixels, over pixels blank in both, linear between the cells'
    centres.

    Parameters
    ----------
    coadd : HscCoadd
    entry : _CcdPsfEntry
    gal, variance : ndarray
        The CCD's image times ``entry.flux_scale``, and its variance plane.
    blank : ndarray of bool
        The CCD's good pixels outside its own detections.

    Returns
    -------
    sky : ndarray
        To subtract from ``gal``.
    noise : float
        Scatter of the blank pixels over the variance plane's.
    """
    ny, nx = gal.shape
    step = 32
    gx, gy = np.meshgrid(np.arange(0, nx + step, step), np.arange(0, ny + step, step))
    x, y = coadd.wcs.all_world2pix(*entry.wcs.pixel_to_sky(gx, gy), 0)
    field = (
        entry.flux_field(gx.ravel(), gy.ravel()).reshape(gx.shape)
        if entry.flux_field else np.ones(gx.shape)
    )
    rows, cols = np.arange(ny) / step, np.arange(nx) / step
    x, y, field = (_bilinear(p, rows, cols) for p in (x, y, field))
    x, y = np.rint(x).astype(int), np.rint(y).astype(int)
    on = (x >= 0) & (y >= 0) & (x < coadd.shape[1]) & (y < coadd.shape[0])
    x[~on] = y[~on] = 0
    bad = coadd.bad_bitmask(("DETECTED", *DEFAULT_BAD_MASK_PLANES))
    blank = blank & on & (coadd.mask[y, x] & bad == 0)
    excess = gal - coadd.image[y, x] / field

    cells = np.full((-(-ny // SKY_CELL), -(-nx // SKY_CELL)), np.nan)
    for i, j in np.ndindex(cells.shape):
        cell = np.s_[i * SKY_CELL:(i + 1) * SKY_CELL, j * SKY_CELL:(j + 1) * SKY_CELL]
        k = blank[cell]
        if k.sum() < SKY_CELL_BLANK * SKY_CELL**2:
            continue
        cells[i, j] = np.median(excess[cell][k])
    empty = np.isnan(cells)
    if empty.all():
        return 0.0, 1.0
    nearest = distance_transform_edt(empty, return_distances=False, return_indices=True)
    sky = _bilinear(
        cells[tuple(nearest)],
        (np.arange(ny) + 0.5) / SKY_CELL - 0.5, (np.arange(nx) + 0.5) / SKY_CELL - 0.5,
    )
    z = (gal[blank] - sky[blank]) / np.sqrt(variance[blank])
    noise = 1.4826 * float(np.median(np.abs(z - np.median(z)))) / entry.flux_scale
    return sky.astype(gal.dtype), noise


def _bilinear(grid, rows, cols):
    """``grid`` at the product of fractional ``rows`` and ``cols``, constant past its edge."""
    def weights(at, n):
        at = np.clip(at, 0, n - 1)
        low = np.minimum(at.astype(int), max(n - 2, 0))
        w = np.zeros((len(at), n))
        w[np.arange(len(at)), low] = 1 - (at - low)
        w[np.arange(len(at)), np.minimum(low + 1, n - 1)] += at - low
        return w

    return weights(rows, grid.shape[0]) @ grid @ weights(cols, grid.shape[1]).T


def _sky_jacobian(wcs, x, y):
    """``[[dudx, dudy], [dvdx, dvdy]]`` [arcsec] at a pixel, u west and v north."""
    ra, dec = wcs.pixel_to_sky(
        np.array([x - 1, x + 1, x, x]), np.array([y, y, y - 1, y + 1])
    )
    dra, ddec = (np.diff(p.reshape(2, 2))[:, 0] * 1800.0 for p in (ra, dec))
    return np.array([-dra * np.cos(np.deg2rad(dec.mean())), ddec])


def galaxy_astrometric_offset(coadd, ra_gal, dec_gal):
    """Per-Tile Astrometric Offset of an HSC Coadd, Measured on Galaxies.

    Centroids reference-catalogue galaxies on the HSC coadd with an iterated
    Gaussian window (sigma 3 pixels) and passes the matched positions to
    :func:`estimate_astrometric_offset`. Galaxies have no proper motion, so
    the offset is free of the stellar proper-motion step between CFIS and
    HSC epochs that a star-based estimate carries (about 35 mas at
    Dec ~ 50 deg).

    Parameters
    ----------
    coadd : HscCoadd
        The HSC coadd.
    ra_gal, dec_gal : array-like
        Reference positions (degrees) of bright, resolved galaxies. All count:
        the coadd may cover any part of the tile.

    Returns
    -------
    AstrometricOffset
        ``HSC - reference`` offset.

    """
    ra_gal = np.asarray(ra_gal, dtype=np.float64)
    dec_gal = np.asarray(dec_gal, dtype=np.float64)

    size = 21
    h = size // 2
    bundle = coadd.extract_stamps(ra_gal, dec_gal, stamp_size=size, eval_psf=False)
    yy, xx = np.mgrid[0:size, 0:size].astype(np.float64)
    x_meas, y_meas, keep = [], [], []
    for i in np.flatnonzero(bundle.valid):
        im = bundle.image[i].astype(np.float64)
        if np.any(bundle.weight[i][h - 3:h + 4, h - 3:h + 4] <= 0):
            continue
        border = np.concatenate([im[0], im[-1], im[:, 0], im[:, -1]])
        im = im - np.median(border)
        xc = h + float(bundle.offsets[i, 1])
        yc = h + float(bundle.offsets[i, 0])
        for _ in range(5):
            w = np.exp(-0.5 * ((xx - xc) ** 2 + (yy - yc) ** 2) / 9.0)
            w *= bundle.weight[i] > 0
            s = float(np.sum(w * im))
            if not s > 0:
                break
            xc, yc = float(np.sum(w * im * xx) / s), float(np.sum(w * im * yy) / s)
            if abs(xc - h) > 3.5 or abs(yc - h) > 3.5:
                break
        else:
            x_meas.append(bundle.int_pos[i, 1] + xc - h)
            y_meas.append(bundle.int_pos[i, 0] + yc - h)
            keep.append(i)
    keep = np.asarray(keep, dtype=int)
    ra_hsc, dec_hsc = coadd.wcs.all_pix2world(
        np.asarray(x_meas), np.asarray(y_meas), 0
    )
    return estimate_astrometric_offset(
        ra_gal[keep], dec_gal[keep], ra_hsc, dec_hsc
    )
