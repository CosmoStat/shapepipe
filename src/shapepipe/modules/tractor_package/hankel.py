"""FOURIER-HANKEL SERSIC TABLE.

Tabulates the Hankel transform ``S_hat_n(q)`` of a unit-flux Sersic profile of
unit half-light radius over ``0.4 <= n <= 6.2`` and ``1e-4 <= q <= 1e3``. The
transform of a galaxy is ``S_hat_n(r_e |A k|)``, read from the table by a
quadratic spline: with straight lines between the knots, chi2 has a kink
wherever a fit crosses one, and the fit stops there. By default the radial profile tapers smoothly by a
half-cosine between 4 and 8 half-light radii; with ``trunc=None`` it matches
GalSim's untruncated Sersic to ``1e-4``.

"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.fft import fht
from scipy.ndimage import spline_filter
from scipy.special import gamma, gammaincinv

from .constants import SERSIC_TRUNC_HI, SERSIC_TRUNC_LO

# Four knots below the smallest index a fit may take (N_MIN): the spline is flat
# at the table's edge, which spoils its slope on the next three knots.
HN_MIN: float = 0.4
HN_MAX: float = 6.2
HN_KNOTS: int = 233  # dn = 0.025
LOGQ_MIN: float = -4.0
LOGQ_MAX: float = 3.0
Q_KNOTS: int = 1024


@lru_cache(maxsize=2)
def hankel_table(
    trunc: tuple[float, float] | None = (SERSIC_TRUNC_LO, SERSIC_TRUNC_HI),
) -> dict[str, np.ndarray]:
    """Compute the 2D Hankel transform table ``S_hat(n, log10(q))``.

    ``S_hat(q)`` is the integral of ``2 pi r I(r) J0(q r) dr``, computed with
    the fast Hankel transform on radii spaced like the table's ``q``. When
    ``trunc = (r_lo, r_hi)`` is given, ``I(r)`` tapers smoothly by a half-cosine
    between ``r_lo`` and ``r_hi`` half-light radii and is renormalised to unit
    total flux. It takes under 0.1 s, once per process.

    Returns
    -------
    dict
        Mapping with ``n_grid``, ``logq_grid``, ``s_hat``, and ``spline``, the
        coefficients of the quadratic spline through ``s_hat``, all float64.

    """
    n_grid = np.linspace(HN_MIN, HN_MAX, HN_KNOTS)
    logq_grid = np.linspace(LOGQ_MIN, LOGQ_MAX, Q_KNOTS)
    dln = np.log(10.0) * (LOGQ_MAX - LOGQ_MIN) / (Q_KNOTS - 1)
    # The transform at logq_grid[j] is on row half - mid + j when the radii are
    # centred on the inverse of logq_grid[mid].
    half, mid = 2048, Q_KNOTS // 2
    lnr = np.arange(-half, half + 1) * dln - np.log(10.0) * logq_grid[mid]
    n = n_grid[:, None]
    b_n = gammaincinv(2.0 * n, 0.5)
    norm = b_n ** (2.0 * n) / (n * gamma(2.0 * n))
    with np.errstate(over="ignore"):
        profile = norm * np.exp(lnr - b_n * np.exp(lnr / n))
    if trunc is not None:
        r_lo, r_hi = trunc
        t = np.clip((np.exp(lnr)[None, :] - r_lo) / (r_hi - r_lo), 0.0, 1.0)
        profile = profile * (0.5 * (1.0 + np.cos(np.pi * t)))
    s_hat = fht(profile, dln, mu=0)[:, half - mid : half - mid + Q_KNOTS]
    s_hat = s_hat / 10.0**logq_grid
    if trunc is not None:
        s_hat = s_hat / s_hat[:, :1]
    return {
        "n_grid": n_grid,
        "logq_grid": logq_grid,
        "s_hat": s_hat,
        "spline": spline_filter(s_hat, order=2, mode="mirror"),
    }
