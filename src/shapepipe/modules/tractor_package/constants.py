"""TRACTOR PHOTOMETRY CONSTANTS.

Shared band ordering, photometric zero points, Galactic extinction
coefficients, model bounds, and output schema constants for ShapePipe's
multi-band Tractor photometry stage.

"""

from __future__ import annotations

# Canonical UNIONS band ordering across the self-contained pipeline:
# z is Subaru HSC (WISHES, ZP 27); z2 is Pan-STARRS z (ZP 30).
BANDS: tuple[str, ...] = ("u", "g", "r", "i", "z", "z2")

# Shared UNIONS TAN tile pixel scale [arcsec / pix] on the 10,000 x 10,000
# CFIS grid.
PIX_SCALE: float = 0.1857

# AB zero points of the UNIONS multi-band coadds.
BAND_ZP: dict[str, float] = {
    "u": 30.0,
    "g": 27.0,
    "r": 30.0,
    "i": 30.0,
    "z": 27.0,
    "z2": 30.0,
}

# Bandpass extinction coefficients A_b / E(B-V) matching UNIONS PhotoPipe.
EXT_COEFF: dict[str, float] = {
    "u": 4.239,
    "g": 3.303,
    "r": 2.285,
    "i": 1.698,
    "z": 1.263,
    "z2": 1.263,
}

# AB magnitude corresponding to 1 micro-Jansky:
# F [uJy] = counts * 10**(-0.4 * (ZP - 23.9)).
AB_UJY_ZP: float = 23.9

# Offset added to native ShapePipe OBJECT_ID so it never collides with
# MegaPipe's TILE_UNIQUE_ID = TILE_ID * 10**6 + NUMBER.
OBJECT_ID_OFFSET: int = 10**12

# Scene bucketing constants for batched GPU/CPU execution.
K_BUCKETS: tuple[int, ...] = (1, 2, 4, 8, 16)
STAMP_SIZES: tuple[int, ...] = (32, 48, 64, 96)
NPSF: int = 41

# Sersic morphology parameterisation: (dx, dy, log r_e [pix], n, g1, g2).
NPAR: int = 6
DX_MAX_PIX: float = 6.0
RE_MIN_PIX: float = 0.02
RE_MAX_PIX: float = 120.0
N_MIN: float = 0.5
N_MAX: float = 6.0
G_MAX: float = 0.9

# Smooth cosine radial taper [r_e] applied to the Sersic profile so total flux
# stays finite and comparable to truncated model fits (SDSS cModel, Tractor).
SERSIC_TRUNC_LO: float = 4.0
SERSIC_TRUNC_HI: float = 8.0

# Fractional surface-brightness error floor added to pixel variance during
# tile fitting (via the 8-neighbour ring average above the stamp border median)
# so high-S/N bright cores do not outweigh the outer light of real galaxies.
MODEL_ERR_FRAC: float = 0.08

# Isotropic Gaussian prior widths on (dx, dy, log r_e, n, g1, g2).
# Position prior is isotropic (1.0 px in both x and y) for rotational symmetry;
# ellipticity prior matches legacypipe (0.25 per component).
PRIOR_SIG: tuple[float, ...] = (1.0, 1.0, 1.5, 1.5, 0.25, 0.25)

# Largest FRACMASKED_<band> (share of the profile without data) of a measured band.
MAX_FRACMASKED: float = 0.5

# Per-object TRACTOR_FLAGS bitmask.
FLAG_NOT_FITTED: int = 1
FLAG_NEIGHBOURS_DROPPED: int = 2
FLAG_BOUND_HIT: int = 4
FLAG_NOT_CONVERGED: int = 8
