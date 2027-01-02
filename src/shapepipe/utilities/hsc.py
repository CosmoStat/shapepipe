"""HSC COADD AND NATIVE LSST COADDPSF READER.

Pure-Python reader for Subaru/HSC coadd FITS files (WHIGS g-band, WISHES
z-band, and LSST deepCoadd_calexp products) that evaluates the embedded LSST
``CoaddPsf`` archive directly without requiring the LSST Science Pipelines
stack, extracts ShapePipe-compatible postage stamps, and estimates per-tile
astrometric offsets against a reference catalogue.

"""

import os
import pickle
import re
from dataclasses import dataclass
from typing import Optional

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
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
    "LONE_LIGHT",
    "STAR_TRAIL",
    "MISPLACED_CHIP",
)

_KEY_VAL_RE = re.compile(r"^\s*([A-Za-z0-9_]+)\s*=\s*(.+?)\s*$")
_BEGIN_RE = re.compile(r"Begin\s+([A-Za-z0-9_]+)")
_END_RE = re.compile(r"End\s+([A-Za-z0-9_]+)")


# Distance [pixels] within which a pixel of the coadd that lost a visit costs a
# galaxy that band unless the missing visit is removed from the PSF.
PSF_WRONG_REACH = 1.5

# HSC single-visit PhotoCalib normalizes stellar fluxes inside a 12-native-pixel
# (2.016") circular aperture, so each visit enters the coadd weighted by 1/f_ap12.
HSC_PHOTOCALIB_APERTURE_RADIUS = 12.0

# Rings [pixels] in which :func:`missing_light` compares a coadd's stars with its
# PSF: from where the PSF's taper begins to where a star of r = 17 is lost in noise.
MISSING_LIGHT_RINGS = np.array([8, 10, 12, 14, 16, 18, 20, 23, 27, 33, 42])

# Distance [arcsec] from every object at which :func:`missing_light` takes the sky
# around a star without neighbours. On 8 simulated tiles whose stars are the PSF
# exactly, the light it then finds is -0.09 +- 0.08% of the flux in g and
# 0.05 +- 0.06% in z; with no sky taken off it is -0.49 and -0.32%.
EMPTY_SKY = 3.0

# A star brighter than this in Gaia's G leaves charge along its chip's column, in
# every row that is read out after its own (:meth:`HscCoadd.mask_star_trails`). In
# g the trail has 0.3 to 0.8 of the sky's noise per pixel for stars of G < 11, 0.1
# at 11.5 and 0.02 at 12.5, and a third of it is left 3,000 rows on.
TRAIL_GMAX = 12.0

# From this chip on, 100 to 103, the rows of the assembled image run against the
# readout: a star's trail lies at smaller y than the star, elsewhere at larger. So it
# does on each of the four, in g and z, for 455 stars of G < 11.5 on 500 coadds.
FIRST_CHIP_READ_FROM_THE_TOP = 100

# Columns masked to either side of the star's own: four fifths of the trail's light.
# Two more would mask over a tenth of every stamp that a trail crosses, and with it
# the band (``EPOCH_MASKED_FRACTION_CUT``).
TRAIL_REACH = 2

# A visit's PSFEx model holds where its total light is within PSF_RUNOFF of that at
# the middle of the chip's stars, and its image within PSF_CHANGE, by the root of the
# summed squares of the pixels. For 10,673 stars with a visit at |u| or |v| > 0.75, on
# 1,076 coadds, the coadd's PSF is then off by more than 5% in area or 0.02 in
# ellipticity in 28.7% of the cases: in 30.0% without the second limit, and in 38.8%
# with every visit kept inside its stars' range instead. Where all visits are inside
# that range it is in 5.8%.
PSF_RUNOFF = 0.1
PSF_CHANGE = 0.25

# Hardware-dead HSC amplifiers, (chip, amplifier of 512 columns): a coadd holds
# nothing of most visits there, though its PSF counts them.
_KNOWN_DEAD_AMPS = frozenset({(43, 0), (94, 2), (0, 1), (33, 0), (33, 1)})

# The columns and rows of a chip [chip pixels] from which and to which its visit is
# in a band's coadds, and how far beyond a dead amplifier, and to either side of the
# chip's middle, it isn't. The step of the inverse variance is a pixel wide, and at
# the same place to 2 on all chips and visits of 16 coadds in g and 8 in z. In z the
# middle lacks 5 columns, too few for a PSF without the visit to be right there.
_VISIT_BOX = {"g": (29.5, 2013.5, 15.5, 4142.5), "z": (18.0, 2025.0, 15.5, 4154.0)}
_HOLE_REACH = {"g": 13.5, "z": 0.0}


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
    psf_wrong : numpy.ndarray or None
        ``(N, S, S)`` boolean mask of pixels where ``psf`` does not match the
        coadd's contributing visits (unrepaired ``REJECTED``, ``CLIPPED``, or
        pixels outside a repaired stamp's dropped-visit region), or ``None`` if
        ``eval_psf=False``.
    n_visits : numpy.ndarray or None
        ``(N,)`` int16 count of contributing HSC visits at each object's
        position (``0`` where invalid), or ``None`` if ``eval_psf=False``.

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
    psf_wrong: Optional[np.ndarray] = None
    n_visits: Optional[np.ndarray] = None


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


def _points_in_polygon(x, y, poly):
    """Vectorized ray-casting point-in-polygon test for coordinate arrays."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    vx = poly[:, 0]
    vy = poly[:, 1]
    inside = np.zeros(x.shape, dtype=bool)
    n = len(vx)
    j = n - 1
    for i in range(n):
        yi, yj = vy[i], vy[j]
        cross = (yi > y) != (yj > y)
        if np.any(cross):
            x_int = vx[i] + (y[cross] - yi) * (vx[j] - vx[i]) / (yj - yi)
            inside[cross] ^= x[cross] < x_int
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


def held_monomials(u, v, degree, basis):
    """PSFEx monomials at ``(u, v)``, or where the chip's model has run off
    there, at the last place on the straight way from the middle of its stars,
    ``(0, 0)``, where it holds.

    A chip's stars span -0.5 to 0.5 in ``u`` and ``v``, and beyond them, or
    between too few of them, its polynomial can take the PSF anywhere: through
    a total light of zero, or at the same light to twice the size. A model
    counts as run off where its light is more than ``PSF_RUNOFF``, or its image
    more than ``PSF_CHANGE``, from that at the middle.
    """
    way = np.linspace(0.0, 1.0, 51)
    monomials = _psfex_monomials(way * u, way * v, degree)
    moved = monomials - monomials[:, :1]
    pixels = basis.reshape(len(basis), -1)
    light = pixels.sum(axis=1)
    products = pixels @ pixels.T
    run_off = np.abs(light @ moved) > PSF_RUNOFF * light[0]
    run_off |= np.sum(moved * (products @ moved), axis=0) > PSF_CHANGE**2 * products[0, 0]
    # The place before the first run-off; the last place of all where there is none.
    return monomials[:, np.argmax(run_off) - 1]


def ap12_mask_for(ny, nx, pixstep):
    """Boolean mask of PSFEx basis pixels within HSC's 12-native-pixel PhotoCalib aperture."""
    if min(ny, nx) // 2 * pixstep < HSC_PHOTOCALIB_APERTURE_RADIUS:
        return None
    yy_m, xx_m = np.mgrid[0:ny, 0:nx]
    rr_nat = np.hypot(xx_m - nx // 2, yy_m - ny // 2) * pixstep
    return rr_nat <= HSC_PHOTOCALIB_APERTURE_RADIUS


def ap12_fraction(basis, poly, ap12_mask):
    """12-native-pixel aperture flux fraction for PSFEx ``basis`` at monomials ``poly``, or 1.0."""
    p = np.asarray(poly, dtype=np.float64)
    if ap12_mask is None:
        return 1.0 if p.ndim == 1 else np.ones(p.shape[:-1], dtype=np.float64)
    msum = p @ np.sum(basis, axis=(1, 2))
    ap12 = p @ np.sum(basis[:, ap12_mask], axis=1)
    good = (msum > 0.0) & (ap12 > 0.0)
    out = np.divide(ap12, msum, out=np.ones_like(msum, dtype=np.float64), where=good)
    return float(out) if p.ndim == 1 else out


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
    f_ap12: float = 1.0
    visit: int = 0
    # Correction maps over the chip and the stamp that each of them multiplies, of a
    # model fitted to the whole visit.
    field: Optional[tuple] = None

    def model(self, x, y):
        """The model stamp at pixel ``(x, y)`` of the chip."""
        u, v = (np.array([x, y]) - self.ctx_offset) / self.ctx_scale
        monomials = (
            _psfex_monomials(u, v, self.degree)
            if self.field is not None
            else held_monomials(u, v, self.degree, self.basis)
        )
        stamp = np.tensordot(monomials, self.basis, axes=(0, 0))
        if self.field is not None:
            maps, stamps = self.field
            rows, cols = maps.shape[1:]
            # The maps' nodes span the chip from edge to edge, -1 to 1 in u and v.
            at = [[(v + 1) / 2 * (rows - 1)], [(u + 1) / 2 * (cols - 1)]]
            amount = [map_coordinates(m, at, order=1, mode="nearest")[0] for m in maps]
            stamp = stamp + np.tensordot(amount, stamps, axes=(0, 0))
        return stamp


@dataclass
class _CoaddDefectModel:
    """Where a coadd lacks visits that its PSF counts, and the inverse variance of
    its sky per unit of their weight, on cells of ``grid_step`` pixels."""

    dead_amps: dict
    c_clean_grid: Optional[np.ndarray]
    grid_step: int
    box: tuple = (-np.inf, np.inf, -np.inf, np.inf)
    reach: float = 0.0

    def on_dead_amp(self, ei, x):
        """Whether columns ``x`` of entry ``ei``'s chip lie on a dead amplifier."""
        x = np.asarray(x)
        return np.any([
            (x > 512 * a - 0.5 - self.reach) & (x < 512 * a + 511.5 + self.reach)
            for a in self.dead_amps.get(ei, ())
        ] or [np.zeros(x.shape, dtype=bool)], axis=0)

    def lacks(self, ei, x, y):
        """Whether the coadd lacks entry ``ei`` at places ``x``, ``y`` of its chip."""
        left, right, bottom, top = self.box
        return (
            (x < left) | (x > right) | (y < bottom) | (y > top)
            | (np.abs(x - 1023.5) < self.reach) | self.on_dead_amp(ei, x)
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
        for col in ("wcs", "psf", "validPolygon")
        if col in col_names
        for v in tab1[col]
        if int(v) > 0
    }
    if h0.get("FILTER_ID") is not None:
        ref_ids.add(int(h0["FILTER_ID"]))
    for r in idx[np.isin(idx["id"], list(ref_ids))]:
        needed.add(ar_hdu + int(r["cat.archive"]))
    return sorted(needed)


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
            else:
                tables[h] = np.array(raw_tab)
        return h0, h1, ar_hdu, idx, tables


def _read_visit_exclusions(folder):
    """Read optional ``exclude_visits.txt`` and ``exclude_chips.txt`` from ``folder``."""
    skip_visits, skip_chips = set(), set()
    vpath = os.path.join(folder, "exclude_visits.txt")
    if os.path.exists(vpath):
        with open(vpath) as f:
            for line in f:
                tok = line.split("#", 1)[0].strip()
                if tok:
                    skip_visits.add(int(tok.split()[0]))
    cpath = os.path.join(folder, "exclude_chips.txt")
    if os.path.exists(cpath):
        with open(cpath) as f:
            for line in f:
                tok = line.split("#", 1)[0].strip()
                if tok:
                    parts = tok.split()
                    skip_chips.add((int(parts[0]), int(parts[1])))
    return skip_visits, skip_chips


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
    ap12_normalize : bool, optional
        Normalize each visit's contribution to equal 12-native-pixel circular
        aperture flux, matching HSC's ``PhotoCalib`` flux scale (default True).
    visit_psfs : str or os.PathLike, optional
        Folder of PSF models fitted to all chips of a visit together,
        ``<visit>.npz`` (:mod:`tael.visit_file`). A visit without a file there keeps
        the coadd's own model of each chip.

    """

    def __init__(self, path, warp_order=3, ap12_normalize=True, visit_psfs=None):
        self.path = os.fspath(path)
        self.warp_order = int(warp_order)
        self.ap12_normalize = bool(ap12_normalize)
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

        self.entries = []
        wcs_cache = {}
        poly_cache = {}
        ap12_cache = {}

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
            # Project CCD boundary vertices and edge midpoints into coadd pixels
            # with a 12 px margin so curved optical-distortion edges are kept.
            if polygon is not None and len(polygon) >= 3:
                pts = polygon
            else:
                pts = np.array(
                    [
                        [bbox[0], bbox[1]],
                        [bbox[2], bbox[1]],
                        [bbox[2], bbox[3]],
                        [bbox[0], bbox[3]],
                    ],
                    dtype=np.float64,
                )
            mids = 0.5 * (pts + np.roll(pts, -1, axis=0))
            bpts = np.vstack((pts, mids))
            bra, bdec = ccd_wcs.pixel_to_sky(bpts[:, 0], bpts[:, 1])
            cx, cy = self.wcs.all_world2pix(bra, bdec, 0)
            margin = 12.0
            coadd_bbox = (
                float(np.min(cx) - margin),
                float(np.max(cx) + margin),
                float(np.min(cy) - margin),
                float(np.max(cy) + margin),
            )

            ap12_key = (ny, nx, pixstep)
            if ap12_key not in ap12_cache:
                ap12_cache[ap12_key] = ap12_mask_for(ny, nx, pixstep)
            p0 = np.zeros(ncomp, dtype=np.float64)
            p0[0] = 1.0
            f_ap12 = ap12_fraction(basis, p0, ap12_cache[ap12_key])

            det_val = int(row["detector"])
            raw_id = int(row["id"]) if "id" in inp_tab.dtype.names else 0
            if det_val == 0 and raw_id >= 200:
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
                    f_ap12=f_ap12,
                    visit=raw_id // 200,
                )
            )
        if visit_psfs:
            self._take_visit_psfs(visit_psfs)

    def _take_visit_psfs(self, folder):
        """Give the chips of each visit that has a file in ``folder`` its model.

        Visits listed in ``exclude_visits.txt`` and ``(visit, chip)`` pairs listed in
        ``exclude_chips.txt`` inside ``folder`` keep the coadd's own PSFEx model.
        """
        from tael.visit_file import read_visit_psf

        skip_visits, skip_chips = _read_visit_exclusions(folder)
        for visit in {entry.visit for entry in self.entries}:
            if visit in skip_visits:
                continue
            path = os.path.join(folder, f"{visit}.npz")
            if not os.path.exists(path):
                continue
            chips = read_visit_psf(path)
            for entry in self.entries:
                if entry.visit != visit or (visit, entry.ccd_id) in skip_chips:
                    continue
                chip = chips.get(entry.ccd_id)
                if chip is None:
                    continue
                entry.basis = chip["B_loc"].astype(np.float64)
                entry.pixstep, entry.degree = chip["sampling"], 2
                entry.ctx_offset = np.array([chip["polzero1"], chip["polzero2"]])
                entry.ctx_scale = np.array([chip["polscal1"], chip["polscal2"]])
                # The first set of maps is the PSF at zero flux, a galaxy's.
                entry.field = chip["grid"][0].astype(np.float64), chip["stamps"].astype(np.float64)
                entry.f_ap12 = ap12_fraction(
                    entry.basis, np.eye(len(entry.basis))[0],
                    ap12_mask_for(*entry.basis.shape[1:], entry.pixstep),
                )

    @property
    def n_ccds(self):
        """Number of contributing single-epoch CCD entries."""
        return len(self.entries)

    def _coadd_to_sky(self, x, y):
        """Convert 0-indexed coadd pixel ``(x, y)`` to ``(ra, dec)`` deg."""
        ra, dec = self.wcs.all_pix2world(x, y, 0)
        return float(ra), float(dec)

    def _cross_on_sky(self, x, y):
        """RA and Dec of coadd pixel ``(x, y)`` and of half a pixel to its right, its
        left, above and below."""
        return self.wcs.all_pix2world(
            x + np.array([0.0, 0.5, -0.5, 0.0, 0.0]), y + np.array([0.0, 0.0, 0.0, 0.5, -0.5]), 0
        )

    def _project(self, ei, ra, dec):
        """Entry ``ei``, where the middle of :meth:`_cross_on_sky` falls on its chip,
        and the local Jacobian."""
        x, y = self.entries[ei].wcs.sky_to_pixel(ra, dec)
        return (
            ei, self.entries[ei], float(x[0]), float(y[0]),
            x[1] - x[2], y[1] - y[2], x[3] - x[4], y[3] - y[4],
        )

    def _project_covering_entries(self, x, y):
        """Return covering entries and local Jacobians at coadd pixel ``(x, y)``."""
        candidates = [
            (ei, e)
            for ei, e in enumerate(self.entries)
            if e.coadd_bbox[0] <= x <= e.coadd_bbox[1]
            and e.coadd_bbox[2] <= y <= e.coadd_bbox[3]
        ]
        if not candidates:
            return []

        ras_fd, decs_fd = self._cross_on_sky(x, y)

        covering = []
        for ei, entry in candidates:
            projected = self._project(ei, ras_fd, decs_fd)
            _, _, xc, yc, *_ = projected
            if not (
                entry.bbox[0] <= xc <= entry.bbox[2]
                and entry.bbox[1] <= yc <= entry.bbox[3]
            ):
                continue
            if entry.polygon is not None and not _point_in_polygon(
                xc, yc, entry.polygon
            ):
                continue
            covering.append(projected)
        return covering

    def entry_weight(self, entry, poly=None):
        """Effective coadd weight for ``entry`` (chip PSF-center 12-px flux scale)."""
        wt = entry.weight / entry.f_ap12 if self.ap12_normalize else float(entry.weight)
        if poly is None:
            return wt
        p = np.asarray(poly)
        return wt if p.ndim <= 1 else np.full(p.shape[:-1], wt, dtype=np.float64)

    def _render_from_covering(
        self,
        covering,
        stamp_size,
        offset,
        exclude_entries=None,
        return_contributors=False,
    ):
        """Render the weight-averaged PSF stamp from pre-projected entries."""
        half = stamp_size // 2
        ox = np.arange(stamp_size, dtype=np.float64) - half - float(offset[0])
        oy = np.arange(stamp_size, dtype=np.float64) - half - float(offset[1])
        gx, gy = np.meshgrid(ox, oy)

        accum = np.zeros((stamp_size, stamp_size), dtype=np.float64)
        wsum = 0.0
        contributors = []

        for ei, entry, xc, yc, dxc_dx, dyc_dx, dxc_dy, dyc_dy in covering:
            if exclude_entries and ei in exclude_entries:
                continue

            model = entry.model(xc, yc)
            wt = self.entry_weight(entry)

            ny, nx = model.shape
            inv_step = 1.0 / entry.pixstep
            mx = (nx // 2) + (dxc_dx * gx + dxc_dy * gy) * inv_step
            my = (ny // 2) + (dyc_dx * gx + dyc_dy * gy) * inv_step

            warped = map_coordinates(
                model,
                [my, mx],
                order=self.warp_order,
                mode="constant",
                cval=0.0,
            )
            flux = float(np.sum(warped))
            if not np.isfinite(flux) or flux <= 0.0:
                continue

            accum += wt * (warped / flux)
            wsum += wt
            if return_contributors:
                contributors.append((entry.ccd_id, wt, xc, yc))

        if wsum <= 0.0:
            return (None, []) if return_contributors else None

        stamp = accum / wsum
        total = float(np.sum(stamp))
        if total > 0.0:
            stamp /= total
        return (stamp, contributors) if return_contributors else stamp

    def evaluate(
        self,
        x,
        y,
        stamp_size=51,
        offset=(0.0, 0.0),
        return_contributors=False,
        exclude_entries=None,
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
        exclude_entries : collection of int, optional
            Entry indices into :attr:`entries` to omit from the weighted sum.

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
        covering = self._project_covering_entries(x, y)
        if not covering:
            return (None, []) if return_contributors else None
        return self._render_from_covering(
            covering,
            stamp_size,
            offset,
            exclude_entries=exclude_entries,
            return_contributors=return_contributors,
        )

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


def slice_stamps(image, positions_rc, rad):
    """Extract ``(2*rad+1)`` stamps with zero padding at image edges.

    Uses the same ``round`` centring convention as
    ``vignetmaker.get_stamps`` (``int_pos = round(pos)``,
    ``offsets = pos - int_pos``) without copying the full coadd array.
    """
    rad = int(rad)
    size = 2 * rad + 1
    ny, nx = image.shape
    pos = np.asarray(positions_rc, dtype=np.float64)
    int_pos = np.round(pos).astype(int)
    offsets = pos - int_pos
    stamps = np.zeros((len(pos), size, size), dtype=image.dtype)
    for k, (row, col) in enumerate(int_pos):
        r0, c0 = row - rad, col - rad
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
    visit_psfs : str or os.PathLike, optional
        Folder of PSF models of whole visits, passed to :class:`HscCoaddPsf`.

    """

    visit_psfs = None

    def __init__(self, path, warp_order=3, visit_psfs=None):
        self.path = os.fspath(path)
        self.visit_psfs = visit_psfs and os.fspath(visit_psfs)
        self._warp_order = int(warp_order)
        self._psf = None
        self._defect_model = None
        self._image = None
        self._mask = None
        self._variance = None
        self._plane_stem = None
        self.offset = None
        # Arcsec from a source's place in the r coadd to that in this one.
        self.r_offset = (0.0, 0.0)
        self.missing_light = np.zeros(len(MISSING_LIGHT_RINGS) - 1)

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

    def _plane(self, name, hdu_index, dtype):
        if self._plane_stem is not None:
            return np.load(f"{self._plane_stem}_{name}.npy", mmap_mode="r")
        if fitsio is not None:
            with fitsio.FITS(self.path, "r") as f:
                return np.asarray(f[hdu_index].read(), dtype=dtype)
        with fits.open(self.path, memmap=False) as hdul:
            return np.asarray(hdul[hdu_index].data, dtype=dtype)

    @property
    def image(self):
        """2D float32 coadd science image."""
        if self._image is None:
            self._image = self._plane("image", 1, np.float32)
        return self._image

    @property
    def mask(self):
        """2D int32 LSST bitmask plane."""
        if self._mask is None:
            self._mask = self._plane("mask", 2, np.int32)
        return self._mask

    @property
    def variance(self):
        """2D float32 coadd variance plane."""
        if self._variance is None:
            self._variance = self._plane("variance", 3, np.float32)
        return self._variance

    def mask_star_trails(self, ra, dec):
        """Flag, as plane ``STAR_TRAIL``, the charge that bright stars at ``ra`` and
        ``dec`` leave along their columns.

        On every chip of the coadd that saw a star, the pixels within
        ``TRAIL_REACH`` columns of it, from its own row to the last one read out,
        which is the chip's top row or, from ``FIRST_CHIP_READ_FROM_THE_TOP`` on,
        its bottom row.
        A coadd's mask lacks them, and where one visit made the coadd nothing
        rejects them: the search takes a trail for a string of galaxies that
        point along the column.

        @sc [decision:shape_measurement.hsc_z_band]
        """
        bit = max(self.mask_bits.values(), default=-1) + 1
        mask = np.array(self.mask)
        across = np.arange(-TRAIL_REACH, TRAIL_REACH + 0.5, 0.5)
        col_star, row_star = self.wcs.all_world2pix(ra, dec, 0)
        for chip in self.psf.entries:
            left, right, bottom, top = chip.coadd_bbox
            near = (
                (col_star > left) & (col_star < right)
                & (row_star > bottom) & (row_star < top)
            )
            x, y = chip.wcs.sky_to_pixel(ra[near], dec[near])
            x_min, y_min, x_max, y_max = chip.bbox
            on = (x >= x_min) & (x <= x_max) & (y >= y_min) & (y <= y_max)
            last = y_min if chip.ccd_id >= FIRST_CHIP_READ_FROM_THE_TOP else y_max
            for x_star, y_star in zip(x[on], y[on]):
                cols, rows = np.meshgrid(
                    x_star + across,
                    np.arange(y_star, last, 0.5 if last > y_star else -0.5),
                )
                sky = chip.wcs.pixel_to_sky(cols.ravel(), rows.ravel())
                col, row = np.rint(self.wcs.all_world2pix(*sky, 0)).astype(int)
                inside = (
                    (row >= 0) & (row < self.shape[0])
                    & (col >= 0) & (col < self.shape[1])
                )
                mask[row[inside], col[inside]] |= np.int32(1 << bit)
        self._mask = mask
        self.mask_bits["STAR_TRAIL"] = bit

    def mask_misplaced_chips(self, chips=None, *, band=None):
        """Flag, as plane ``MISPLACED_CHIP``, pixels covered by misplaced chips.

        ``chips`` is a sequence of :class:`MisplacedChip` records, a CSV path,
        or ``None`` to load the packaged survey-wide list for ``band``. When
        the coadd filename names a CFIS tile, records listing ``coadds`` only
        apply to that tile, preventing per-tile astrometric failures from
        masking neighbouring coadds where the same ``(visit, ccd)`` is clean.
        Whole-coadd failure rows (``visit == 0`` with matching ``coadds``) mask
        the full tile; per-chip rows require ``(visit, ccd)`` in the coadd PSF.
        """
        from shapepipe.utilities.hsc_misplaced import (
            MISPLACED_MASK_PLANE,
            parse_cfis_tile,
            read_misplaced_chips,
        )

        use_band = band or self.band
        if chips is None:
            records = read_misplaced_chips(band=use_band)
        elif isinstance(chips, (str, os.PathLike)):
            records = read_misplaced_chips(chips, band=use_band)
        else:
            records = tuple(chips)
        if not records:
            return 0

        tile_name = parse_cfis_tile(self.path)
        present = (
            {
                (e.visit, e.ccd_id)
                for e in self.psf.entries
                if e.visit > 0
            }
            if self.has_psf
            else set()
        )
        matched = []
        for r in records:
            if tile_name is not None and r.coadds and tile_name not in r.coadds:
                continue
            if r.visit > 0:
                if self.has_psf and (r.visit, r.ccd) in present:
                    matched.append(r)
            elif r.coadds:
                if tile_name is not None and tile_name in r.coadds:
                    matched.append(r)
                elif chips is not None and tile_name is None:
                    matched.append(r)
            elif chips is not None:
                matched.append(r)
        if not matched:
            return 0

        ny, nx = self.shape
        bit = self.mask_bits.get(
            MISPLACED_MASK_PLANE, max(self.mask_bits.values(), default=-1) + 1
        )
        mask = None
        n_painted = 0
        for rec in matched:
            cx, cy = self.wcs.all_world2pix(rec.ra, rec.dec, 0)
            if not (np.all(np.isfinite(cx)) and np.all(np.isfinite(cy))):
                continue
            c0 = max(0, int(np.floor(np.min(cx))))
            c1 = min(nx, int(np.ceil(np.max(cx))) + 1)
            r0 = max(0, int(np.floor(np.min(cy))))
            r1 = min(ny, int(np.ceil(np.max(cy))) + 1)
            if c0 >= c1 or r0 >= r1:
                continue
            yy, xx = np.mgrid[r0:r1, c0:c1]
            poly = np.column_stack((cx, cy))
            inside = _points_in_polygon(xx, yy, poly)
            if np.any(inside):
                if mask is None:
                    mask = np.array(self.mask)
                mask[r0:r1, c0:c1][inside] |= np.int32(1 << bit)
                n_painted += 1
        if mask is not None:
            self._mask = mask
            self.mask_bits[MISPLACED_MASK_PLANE] = bit
        return n_painted

    def save_prepared(self, path, offset):
        """Pickle this coadd (without planes, PSF, or WCS) to ``path``, and write
        its raw image, mask, and variance planes as ``.npy`` files beside it."""
        stem = os.path.splitext(path)[0]
        for name in ("image", "mask", "variance"):
            np.save(f"{stem}_{name}.npy", getattr(self, name))
        if (
            "REJECTED" in self.mask_bits
            and "AR_HDU" in self._h0
            and "PSF_ID" in self._h0
        ):
            _ = self.defect_model
        state = dict(self.__dict__)
        for key in ("_image", "_mask", "_variance", "_psf", "_plane_stem", "wcs"):
            state[key] = None
        state["offset"] = offset
        with open(path, "wb") as f:
            pickle.dump(state, f)

    @classmethod
    def load_prepared(cls, path):
        """Open a coadd written by :meth:`save_prepared`, mapping its planes read-only.

        Raises :class:`TooFewMatches` where the pickle holds, in place of a
        coadd, the reason why the tile has none that is aligned.
        """
        with open(path, "rb") as f:
            state = pickle.load(f)
        if isinstance(state, str):
            raise TooFewMatches(state)
        obj = cls.__new__(cls)
        obj.__dict__.update(state)
        if not hasattr(obj, "_defect_model"):
            obj._defect_model = None
        obj._plane_stem = os.path.splitext(path)[0]
        obj.wcs = WCS(obj.wcs_header)
        return obj

    def write_prepared_image(self, image, good):
        """Write ``image``, Tractor's without its sky, into this prepared coadd's
        ``<stem>_image.npy``, from which :meth:`extract_stamps` cuts.

        Outside ``good`` it holds minus the sky, which is added to the coadd's own
        counts there: the shape fit reads pixels that Tractor masks (``CR``).
        """
        plane = np.load(f"{self._plane_stem}_image.npy", mmap_mode="r+")
        plane[good] = image[good]
        plane[~good] += image[~good]
        plane.flush()

    @classmethod
    def add_prepared_mask_plane(cls, path, plane, patch, cell=10):
        """Set bit ``plane`` in a prepared coadd's ``<stem>_mask.npy`` and pickle."""
        if not patch.any():
            return
        path = os.fspath(path)
        with open(path, "rb") as f:
            state = pickle.load(f)
        if isinstance(state, str):
            return
        mask_bits = state["mask_bits"]
        bit = mask_bits.get(plane, max(mask_bits.values(), default=-1) + 1)
        mask_bits[plane] = bit
        stem = os.path.splitext(path)[0]
        mask = np.load(f"{stem}_mask.npy", mmap_mode="r+")
        rows, cols = (cell * side for side in patch.shape)
        mask[:rows, :cols][patch.repeat(cell, 0).repeat(cell, 1)] |= np.int32(1 << bit)
        mask.flush()
        with open(path, "wb") as f:
            pickle.dump(state, f)

    @property
    def psf(self):
        """Lazily loaded :class:`HscCoaddPsf` instance."""
        if self._psf is None:
            self._psf = HscCoaddPsf(
                self.path, warp_order=self._warp_order, visit_psfs=self.visit_psfs
            )
        return self._psf

    @property
    def defect_model(self):
        """Per-tile missing-visit defect map built from the coadd's mask and variance."""
        if self._defect_model is None:
            self._defect_model = self._build_defect_model()
        return self._defect_model

    def _build_defect_model(self):
        """Find the known dead amplifiers whose visit the inverse variance lacks.

        A coadd without a ``REJECTED`` plane is a simulated one, whose image holds
        every visit that its PSF counts.
        """
        rej_bit = self.bad_bitmask(("REJECTED",))
        if not rej_bit or "AR_HDU" not in self._h0 or "PSF_ID" not in self._h0:
            return _CoaddDefectModel({}, None, 16)

        ny, nx = self.shape
        step = 16 if min(ny, nx) >= 1024 else max(4, min(16, min(ny, nx) // 32))
        gy_n, gx_n = ny // step, nx // step
        cells = (slice(gy_n * step), slice(gx_n * step))
        model = _CoaddDefectModel(
            {}, None, step, _VISIT_BOX[self.psf.band], _HOLE_REACH[self.psf.band]
        )

        # Median inverse variance of each cell's sky, where no plane says that a
        # visit is missing.
        var, mask = self.variance[cells], self.mask[cells]
        sky = (var > 0) & (mask & self.bad_bitmask(
            (*DEFAULT_BAD_MASK_PLANES, "DETECTED", "CLIPPED", "REJECTED")
        ) == 0)
        iv = np.divide(1.0, var, out=np.full(var.shape, np.nan, np.float32), where=sky)
        iv = iv.reshape(gy_n, step, gx_n, step).swapaxes(1, 2).reshape(gy_n, gx_n, -1)
        enough = np.isfinite(iv).sum(axis=2) >= max(4, step * step // 32)
        iv_sky = np.full((gy_n, gx_n), np.nan)
        iv_sky[enough] = np.nanmedian(iv[enough], axis=1)

        # Weight of the visits that each cell holds for certain, and the cells on
        # each amplifier that may be dead.
        weight = np.zeros((gy_n, gx_n))
        entries, dead = self.psf.entries, {}
        for ei, near, x, y, on in self._chips_on_cells(step):
            entry = entries[ei]
            on &= ~model.lacks(ei, x, y)
            for amp in range(4):
                if (entry.ccd_id, amp) in _KNOWN_DEAD_AMPS:
                    of_amp = on & (x // 512 == amp)
                    on &= ~of_amp
                    if of_amp.sum() >= 8:
                        dead[ei, amp] = np.zeros((gy_n, gx_n), dtype=bool)
                        dead[ei, amp][near] = of_amp
            weight[near][on] += entry.weight
        possibly_dead = np.any(list(dead.values()) or [weight < 0], axis=0)

        def smooth(good):
            ratio = np.where(good, iv_sky / np.maximum(weight, 1e-12), 0.0)
            n1, d1, n2, d2 = (
                gaussian_filter(a, sigma, mode="nearest")
                for sigma in (6.0, 20.0) for a in (ratio, good.astype(np.float64))
            )
            return np.where(
                d1 > 0.05, n1 / np.maximum(d1, 1e-12),
                np.where(d2 > 0.01, n2 / np.maximum(d2, 1e-12), np.median(ratio[good])),
            )

        good = enough & (weight > 0)
        if not np.any(good & ~possibly_dead):
            return model
        present, limit = (), 0.5
        if self.psf.band == "z":
            flagged = (mask & rej_bit != 0).reshape(gy_n, step, gx_n, step).mean((1, 3))
            present = [1 - flagged[on].mean() for on in dead.values()]
            limit = 0.15
        elif dead:
            # The share of each visit that is there: least squares over all cells.
            seen = possibly_dead & enough
            rest = iv_sky[seen] / smooth(good & ~possibly_dead)[seen] - weight[seen]
            design = np.column_stack(
                [entries[ei].weight * on[seen] for (ei, _), on in dead.items()]
            )
            present = np.linalg.lstsq(design, rest, rcond=None)[0]
        gone = {key for key, share in zip(dead, present) if share <= limit}
        for (ei, amp), on in dead.items():
            # The two of chip 33 fail together.
            twin = (ei, 1 - amp)
            if (ei, amp) in gone and (twin not in dead or twin in gone):
                model.dead_amps[ei] = (*model.dead_amps.get(ei, ()), amp)
            else:
                weight[on] += entries[ei].weight
        good = enough & (weight > 0)
        model.c_clean_grid = smooth(good)
        return model

    def _chips_on_cells(self, step):
        """Yield for each entry of the PSF its number, the cells of ``step`` pixels
        near its chip, where their middles lie on the chip, and which are on it."""
        rows, cols = (side // step for side in self.shape)
        middles = [np.arange(n) * step + (step - 1) / 2.0 for n in (cols, rows)]
        ra, dec = self.wcs.all_pix2world(*np.meshgrid(*middles), 0)
        for ei, entry in enumerate(self.psf.entries):
            x0, x1, y0, y1 = (int(edge // step) for edge in entry.coadd_bbox)
            near = tuple(
                slice(max(low, 0), max(high + 2, 0)) for low, high in ((y0, y1), (x0, x1))
            )
            x, y = entry.wcs.sky_to_pixel(ra[near], dec[near])
            on = (
                (x >= entry.bbox[0]) & (x <= entry.bbox[2])
                & (y >= entry.bbox[1]) & (y <= entry.bbox[3])
            )
            if entry.polygon is not None:
                on[on] = _points_in_polygon(x[on], y[on], entry.polygon)
            yield ei, near, x, y, on

    @property
    def has_psf(self):
        """Whether the file holds the PSFs of its visits."""
        return "AR_HDU" in self._h0 and "PSF_ID" in self._h0

    def psf_map(self, size, n_cell=10, step=16):
        """The PSF all over the coadd, of the chips that it holds at each place.

        Cells of ``step`` pixels with the same chips share a PSF within each of
        ``n_cell`` x ``n_cell`` parts of the coadd: the weighted mean of those of
        the chips, each taken in the middle of what it covers of the part. A PSF is
        centred where a source at its place in the r coadd appears here
        (:attr:`r_offset`), and has the light that the coadd's stars have beyond it
        (:func:`missing_light`).

        Returns
        -------
        psf : numpy.ndarray
            ``(n, size, size)``, each of unit sum within ``size // 2 + 0.5`` pixels.
        index : numpy.ndarray
            Which of them each cell has, ``(rows, columns)``; the nearest one's
            where no chip is.
        """
        shape = rows, cols = tuple(side // step for side in self.shape)
        chip, held = np.zeros((2, len(self.psf.entries), rows, cols), dtype=bool)
        for ei, near, x, y, on in self._chips_on_cells(step):
            chip[ei][near] = on
            held[ei][near] = on & ~self.defect_model.lacks(ei, x, y)
        held |= chip & ~held.any(axis=0)
        covered = held.any(axis=0)

        ra, dec = apply_astrometric_offset(
            *self.wcs.all_pix2world(self.shape[1] / 2, self.shape[0] / 2, 0), self.r_offset
        )
        offset = np.subtract(self.wcs.all_world2pix(ra, dec, 0), np.array(self.shape[::-1]) / 2)
        inside = np.hypot(*(np.indices((size, size)) - size // 2)) < size // 2 + 0.5
        beyond = with_missing_light(
            np.zeros((size, size)), self.missing_light, size, offset[::-1]
        )

        psf, index = [], np.zeros(shape, dtype=np.int32)
        weight = np.array([self.psf.entry_weight(entry) for entry in self.psf.entries])
        for part in np.ndindex(n_cell, n_cell):
            box = tuple(
                slice(i * side // n_cell, (i + 1) * side // n_cell)
                for i, side in zip(part, shape)
            )
            row, col = np.nonzero(covered[box])
            here = held[:, box[0], box[1]][:, row, col]
            chips = np.flatnonzero(here.any(axis=1))
            if not len(chips):
                continue
            stamps = []
            for ei in chips:
                r, c = row[here[ei]], col[here[ei]]
                i = np.argmin((r - np.median(r)) ** 2 + (c - np.median(c)) ** 2)
                y, x = (
                    (edge.start + n) * step + (step - 1) / 2.0
                    for edge, n in zip(box, (r[i], c[i]))
                )
                middle = self.psf._project(ei, *self.psf._cross_on_sky(x, y))
                stamps.append(self.psf._render_from_covering([middle], size, offset))
            sets, which = np.unique(here[chips], axis=1, return_inverse=True)
            share = sets.T * weight[chips]
            mean = np.tensordot(share / share.sum(axis=1, keepdims=True), stamps, axes=1)
            index[box][row, col] = sum(map(len, psf)) + which.ravel()
            psf.append(((mean + beyond) * inside).astype(np.float32))
        psf = np.concatenate(psf)
        psf /= psf.sum(axis=(1, 2), keepdims=True)
        nearest = distance_transform_edt(~covered, return_distances=False, return_indices=True)
        return psf, index[tuple(nearest)]

    def _psf_of_visits_there(self, x, y, offset, image, mask, variance):
        """The PSF at coadd pixel ``(x, y)`` of the visits that the coadd holds
        there, and the pixels of its stamp where it is wrong.

        It is wrong where a visit was clipped or rejected for a reason other than
        those of ``defect_model``, on the other side of a dead amplifier's border,
        and all over a stamp whose centre has less inverse variance than these
        visits give. In z ``REJECTED`` tells the last where no visit is left out.
        """
        model = self.defect_model
        covering = self.psf._project_covering_entries(x, y)
        gone = {ei for ei, _, xc, yc, *_ in covering if model.lacks(ei, xc, yc)}
        if len(gone) == len(covering):
            gone = set()
        psf, contributors = self.psf._render_from_covering(
            covering, len(image), offset, exclude_entries=gone,
            return_contributors=True,
        )
        if psf is None:
            return None, None, 0
        gx, gy = np.meshgrid(*(np.arange(len(image)) - len(image) // 2 - o for o in offset))
        border = np.zeros(image.shape, dtype=bool)
        explained = np.zeros(image.shape, dtype=bool)
        for ei, entry, xc, yc, dxc_dx, dyc_dx, dxc_dy, dyc_dy in covering:
            if ei in gone or ei in model.dead_amps:
                xs = xc + dxc_dx * gx + dxc_dy * gy
                ys = yc + dyc_dx * gx + dyc_dy * gy
                on = (
                    (xs >= entry.bbox[0]) & (xs <= entry.bbox[2])
                    & (ys >= entry.bbox[1]) & (ys <= entry.bbox[3])
                )
                border |= on & (model.on_dead_amp(ei, xs) != model.on_dead_amp(ei, xc))
                if ei in gone:
                    explained |= on & model.lacks(ei, xs, ys)
        clipped = mask & self.bad_bitmask(("CLIPPED",)) != 0
        rejected = mask & self.bad_bitmask(("REJECTED",)) != 0
        wrong = clipped | border | (rejected & ~explained)

        if model.c_clean_grid is not None and (gone or self.psf.band == "g"):
            held = [entry.weight for ei, entry, *_ in covering if ei not in gone]
            near = (np.hypot(gx, gy) <= 4) & (variance > 0) & ~clipped
            near &= mask & self.bad_bitmask() == 0
            near &= image < 5 * np.sqrt(np.maximum(variance, 0))
            if near.sum() >= 12:
                row, col = (
                    min(int(at // model.grid_step), n - 1)
                    for at, n in zip((y, x), model.c_clean_grid.shape)
                )
                there = np.median(1 / variance[near]) / model.c_clean_grid[row, col]
                if sum(held) - there > max(0.5 * min(held), 0.1 * sum(held)):
                    wrong[:] = True
        return psf, wrong, len(contributors)

    def bad_bitmask(self, bad_mask_planes=DEFAULT_BAD_MASK_PLANES):
        """Compute integer bitmask combining ``bad_mask_planes``."""
        bits = 0
        for name in bad_mask_planes:
            if name in self.mask_bits:
                bits |= 1 << self.mask_bits[name]
        return bits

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
        psf_wrong_stamps = (
            np.zeros((n, stamp_size, stamp_size), dtype=bool)
            if eval_psf
            else None
        )
        n_visits = (
            np.zeros(n, dtype=np.int16)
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
                psf_wrong=psf_wrong_stamps,
                n_visits=n_visits,
            )

        idx = np.where(in_bounds)[0]
        pos_rc = np.column_stack((y_pix[idx], x_pix[idx]))
        (im_v, ip_rc, off_rc), (mask_v, _, _), (var_v, _, _) = (
            slice_stamps(plane, pos_rc, rad)
            for plane in (self.image, self.mask, self.variance)
        )

        # Inverse variance, 0 on flagged pixels: masked, not finite, or
        # beyond the coadd, where the variance is 0.
        bad_bits_mask = self.bad_bitmask(bad_mask_planes)
        bad_bits = mask_v & bad_bits_mask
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
            for k, gi in enumerate(idx):
                psf, wrong, n_vis = self._psf_of_visits_there(
                    x_pix[gi], y_pix[gi], off_rc[k, ::-1], im_v[k], mask_v[k], var_v[k]
                )
                if psf is None:
                    valid[gi] = False
                else:
                    psf_stamps[gi] = psf
                    psf_wrong_stamps[gi] = wrong
                    n_visits[gi] = n_vis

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
            psf_wrong=psf_wrong_stamps,
            n_visits=n_visits,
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


def _centroid(image, weight, offset):
    """``(row, col)`` of an object near a stamp's centre, by an iterated Gaussian
    window (sigma 3 pixels) from ``offset`` off it; ``None`` where a bad pixel
    lies in the core or the window walks away."""
    h = len(image) // 2
    if np.any(weight[h - 3:h + 4, h - 3:h + 4] <= 0):
        return None
    yy, xx = np.mgrid[0:len(image), 0:len(image)].astype(np.float64)
    yc, xc = h + float(offset[0]), h + float(offset[1])
    for _ in range(5):
        w = np.exp(-0.5 * ((xx - xc) ** 2 + (yy - yc) ** 2) / 9.0) * (weight > 0)
        s = float(np.sum(w * image))
        if not s > 0:
            return None
        yc, xc = float(np.sum(w * image * yy) / s), float(np.sum(w * image * xx) / s)
        if abs(xc - h) > 3.5 or abs(yc - h) > 3.5:
            return None
    return yc, xc


def _rings(image, r):
    """Median of a stamp in each of :data:`MISSING_LIGHT_RINGS`, over that beyond the last."""
    ring = np.digitize(r, MISSING_LIGHT_RINGS)
    n = len(MISSING_LIGHT_RINGS)
    return np.array([np.median(image[ring == k]) for k in range(1, n)]) - np.median(image[ring == n])


def missing_light(coadd, ra, dec, ra_all, dec_all):
    """The light of a coadd's stars that its PSF doesn't have, as a share of a
    star's flux per pixel in each of :data:`MISSING_LIGHT_RINGS`.

    The coadd's PSF ends in a taper at 2 to 3.4 arcsec, where stars shine on.
    Metacalibration leaves what the PSF lacks in the sheared images as a ring,
    in which the search finds objects. How much is missing grows with the
    seeing, so each coadd's own stars, at ``ra`` and ``dec``, say it: the median
    over them of star minus PSF, both at one flux within 5 pixels.

    Stars that SExtractor flags for no neighbour stand in emptier sky than the
    corners of their stamps, by the same counts whatever their flux. The same
    rings at random places more than ``EMPTY_SKY`` from every object of the
    catalogue, ``ra_all`` and ``dec_all``, measure that, and it is taken off.
    """
    size = 2 * MISSING_LIGHT_RINGS[-1] + 7
    h = size // 2
    yy, xx = np.mgrid[0:size, 0:size]
    reach = MISSING_LIGHT_RINGS[-1]
    b = coadd.extract_stamps(np.asarray(ra), np.asarray(dec), stamp_size=size, eval_psf=False)
    light, flux = [], []
    for i in np.flatnonzero(b.valid):
        im = b.image[i].astype(np.float64)
        centre = _centroid(im, b.weight[i], b.offsets[i])
        if centre is None:
            continue
        r = np.hypot(yy - centre[0], xx - centre[1])
        psf = coadd.psf.evaluate(
            *b.pixel_pos[i], stamp_size=size, offset=(centre[1] - h, centre[0] - h)
        )
        if psf is None or np.any((r < reach) & (b.weight[i] <= 0)):
            continue
        im -= np.median(im[r > reach])
        core = r < 5
        flux.append(np.sum(im[core] * psf[core]) / np.sum(psf[core] ** 2))
        light.append(_rings(im - flux[-1] * psf, r))
    if not light:
        return np.zeros(len(MISSING_LIGHT_RINGS) - 1)

    at = np.column_stack(coadd.wcs.all_world2pix(ra_all, dec_all, 0))
    xy = np.random.default_rng(0).uniform(at.min(0), at.max(0), (2000, 2))
    scale = 3600 * np.sqrt(np.abs(np.linalg.det(coadd.wcs.pixel_scale_matrix)))
    xy = xy[cKDTree(at).query(xy)[0] * scale > EMPTY_SKY]
    b = coadd.extract_stamps(*coadd.wcs.all_pix2world(*xy.T, 0), stamp_size=size, eval_psf=False)
    r = np.hypot(yy - h, xx - h)
    empty = [
        _rings(b.image[i].astype(np.float64), r) for i in np.flatnonzero(b.valid)
        if np.all(b.weight[i][r < reach] > 0)
    ]
    sky = np.median(empty, axis=0) if empty else 0.0
    return np.median((np.array(light) - sky) / np.array(flux)[:, None], axis=0)


def with_missing_light(psf, missing, size, offset=(0.0, 0.0)):
    """A PSF stamp of unit sum, padded to ``size`` pixels, with the light that
    :func:`missing_light` measured added about its centre, ``offset``
    ``(row, col)`` from the middle pixel. A point source has its flux within
    5 pixels unchanged, so the sum is one plus the share of the light added."""
    pad = (size - len(psf)) // 2
    row, col = (np.arange(size) - size // 2 - o for o in offset)
    edges = MISSING_LIGHT_RINGS
    return np.pad(psf, pad) + np.interp(
        np.hypot(row[:, None], col), [edges[0], *(edges[:-1] + edges[1:]) / 2, edges[-1]],
        [0.0, *missing, 0.0],
    )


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
    x_meas, y_meas, keep = [], [], []
    for i in np.flatnonzero(bundle.valid):
        im = bundle.image[i].astype(np.float64)
        border = np.concatenate([im[0], im[-1], im[:, 0], im[:, -1]])
        centre = _centroid(im - np.median(border), bundle.weight[i], bundle.offsets[i])
        if centre is not None:
            y_meas.append(bundle.int_pos[i, 0] + centre[0] - h)
            x_meas.append(bundle.int_pos[i, 1] + centre[1] - h)
            keep.append(i)
    keep = np.asarray(keep, dtype=int)
    ra_hsc, dec_hsc = coadd.wcs.all_pix2world(
        np.asarray(x_meas), np.asarray(y_meas), 0
    )
    return estimate_astrometric_offset(
        ra_gal[keep], dec_gal[keep], ra_hsc, dec_hsc
    )
