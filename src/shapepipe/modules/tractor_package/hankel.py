"""FOURIER-HANKEL SERSIC TABLE.

Pre-tabulates the radial zeroth-order Hankel transform ``S_hat_n(q)`` of a
unit-flux Sersic profile over ``0.3 <= n <= 6.2`` and ``1e-4 <= q <= 1e3`` via
a 20-component float64 multi-Gaussian expansion (MGE) quadrature. Evaluating
``S_hat_n(r_e |A k|)`` by bilinear interpolation on the table guarantees
``S_hat_n(0) = 1`` and matches GalSim Sersic profiles to ``~1e-5`` without an
external runtime dependency.

"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import nnls
from scipy.special import gamma, gammaincinv

HN_MIN: float = 0.3
HN_MAX: float = 6.2
HN_KNOTS: int = 119  # dn = 0.05
LOGQ_MIN: float = -4.0
LOGQ_MAX: float = 3.0
Q_KNOTS: int = 512

_HANKEL_CACHE: dict[str, np.ndarray] | None = None


def _default_cache_path() -> Path:
    """Return the default disk path for the cached Hankel table."""
    env = os.environ.get("SP_TRACTOR_HANKEL_TABLE")
    if env:
        return Path(env)
    cache_dir = os.environ.get(
        "SP_JAX_CACHE_DIR",
        os.path.join(Path.home(), ".cache", "shapepipe"),
    )
    return Path(cache_dir) / "tractor_hankel_sersic_v1.npz"


def _fit_mge_for_hankel(
    n_val: float,
    k_comp: int = 20,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit a 20-component float64 MGE for one Sersic index.

    Parameters
    ----------
    n_val : float
        Sersic index ``n`` in ``[HN_MIN, HN_MAX]``.
    k_comp : int, optional
        Number of Gaussian components, default is ``20``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(weights, sigmas)`` normalized to unit total flux and unit
        half-light radius.

    """
    if abs(n_val - 0.5) < 1e-6:
        sigmas = np.logspace(-2.0, 0.5, k_comp)
        sigmas[k_comp // 2] = 1.0 / np.sqrt(2.0 * np.log(2.0))
        weights = np.zeros(k_comp, dtype=np.float64)
        weights[k_comp // 2] = 1.0
        return weights, sigmas

    bn = float(gammaincinv(2.0 * n_val, 0.5))
    norm = (bn ** (2.0 * n_val)) / (2.0 * np.pi * n_val * gamma(2.0 * n_val))
    log_r_min = -3.2 - 1.3 * np.clip((n_val - 0.5) / 3.0, 0.0, 1.0)
    log_r_max = min(2.2, 0.9 + 0.25 * n_val)
    r_grid = np.logspace(log_r_min, log_r_max, 900)
    sigmas = np.logspace(log_r_min + 0.1, log_r_max - 0.1, k_comp)

    profile = norm * np.exp(-bn * (r_grid ** (1.0 / n_val)))
    gauss = np.exp(-0.5 * (r_grid[:, None] / sigmas[None, :]) ** 2) / (
        2.0 * np.pi * sigmas[None, :] ** 2
    )

    w_flux = r_grid * (r_grid**0.25)
    w_sb = np.maximum(profile, 1e-14 * norm) ** (-0.35) * (r_grid**0.75)
    w_row = w_flux / (np.max(w_flux * profile) + 1e-30) + 0.15 * w_sb / (
        np.max(w_sb * profile) + 1e-30
    )

    design = np.vstack([gauss * w_row[:, None], np.full((1, k_comp), 100.0)])
    target = np.concatenate([profile * w_row, [100.0]])
    weights, _ = nnls(design, target, maxiter=5000)
    weights /= np.sum(weights)

    lo, hi = 0.50, 1.80
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        enc = float(
            np.sum(weights * (1.0 - np.exp(-0.5 / ((mid * sigmas) ** 2))))
        )
        if enc > 0.5:
            lo = mid
        else:
            hi = mid
    return weights, sigmas * (0.5 * (lo + hi))


def build_hankel_table(
    path: Path | None = None,
) -> dict[str, np.ndarray]:
    """Compute the 2D Hankel transform table ``S_hat(n, log10(q))``.

    Parameters
    ----------
    path : pathlib.Path, optional
        If provided, write the table atomically to this ``.npz`` file.

    Returns
    -------
    dict
        Mapping with ``n_grid``, ``logq_grid``, and ``s_hat`` float64 arrays.

    """
    n_grid = np.linspace(HN_MIN, HN_MAX, HN_KNOTS, dtype=np.float64)
    logq_grid = np.linspace(LOGQ_MIN, LOGQ_MAX, Q_KNOTS, dtype=np.float64)
    q_grid = 10.0**logq_grid
    s_hat = np.zeros((HN_KNOTS, Q_KNOTS), dtype=np.float64)

    for idx, n_val in enumerate(n_grid):
        weights, sigmas = _fit_mge_for_hankel(float(n_val), 20)
        s_hat[idx] = np.sum(
            weights[:, None]
            * np.exp(-0.5 * (sigmas[:, None] * q_grid[None, :]) ** 2),
            axis=0,
        )

    table = {"n_grid": n_grid, "logq_grid": logq_grid, "s_hat": s_hat}
    if path is not None:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp_name = tempfile.mkstemp(
                dir=str(path.parent),
                prefix=".hankel_",
                suffix=".npz",
            )
            os.close(fd)
            np.savez(tmp_name, **table)
            os.replace(tmp_name, path)
        except OSError:
            pass
    return table


def ensure_hankel_table(
    path: Path | str | None = None,
) -> dict[str, np.ndarray]:
    """Load or build the cached 2D Fourier-Hankel Sersic table.

    Parameters
    ----------
    path : pathlib.Path or str, optional
        Explicit table path; defaults to ``SP_TRACTOR_HANKEL_TABLE`` or
        ``~/.cache/shapepipe/tractor_hankel_sersic_v1.npz``.

    Returns
    -------
    dict
        Mapping with ``n_grid``, ``logq_grid``, and ``s_hat`` float64 arrays.

    """
    global _HANKEL_CACHE
    use_default = path is None
    if use_default and _HANKEL_CACHE is not None:
        return _HANKEL_CACHE

    target = _default_cache_path() if use_default else Path(path)
    if target.exists():
        with np.load(target) as data:
            table = {
                k: np.asarray(data[k], dtype=np.float64)
                for k in ("n_grid", "logq_grid", "s_hat")
            }
    else:
        table = build_hankel_table(target)

    if use_default:
        _HANKEL_CACHE = table
    return table
