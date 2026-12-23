"""Per-star fit table (``STAR_FIT``) and exposure precision-matrix reconstruction.

Every PSF model with a cross-CCD star-following layer (``joint_stars``,
``jax_pixel``, ``stack5``, ``stack5_shared_optics``, and the other standalone
JAX pixel PSF modes) writes a ``STAR_FIT`` binary table into each CCD's
``.psf`` file alongside ``STAR_FIELD``. Each row records one star used in the
galaxies' fit on that CCD:

- pixel position ``(X, Y)`` on the CCD (``XWIN_IMAGE``, ``YWIN_IMAGE``),
- sky position ``(RA, DEC)`` in degrees (``XWIN_WORLD``, ``YWIN_WORLD``),
- photometry ``SNR`` (``SNR_WIN``) and ``MAG`` (``MAG_AUTO``),
- the final-solve data values ``(Y_G1, Y_G2, Y_T)`` and diagonal noise
  variances ``(N_G1, N_G2, N_T)`` in the focal-plane frame,
- the leave-one-out shift ``(DG1_LOO, DG2_LOO, DT_LOO)`` of the model at that
  star when it is removed from the second-stage fit (model without star minus
  model with star, in the focal-plane frame).

The ``STAR_FIT`` header carries the kernel name and fitted hyperparameters so
that :func:`rebuild_exposure_precision` can reconstruct the inverse covariance
``P = (K + N)^{-1}`` and ``u = P y`` of the galaxies' fit to numerical
precision from the ``STAR_FIT`` tables of one exposure alone, without JAX.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable, Mapping, Optional, Sequence

import numpy as np
from astropy.io import fits
from scipy.linalg import cho_factor, cho_solve, solve_triangular

from shapepipe.modules.jax_psf_package.optics_prior import (
    DEFAULT_OPTICS_PRIOR_PATH,
    build_optics_basis,
    load_optics_prior,
)
from shapepipe.modules.psfex_reg_package import psfex_reg as reg

ARCMIN = 0.187 / 60.0  # arcmin per MegaCam pixel
STAR_FIT_HDU = "STAR_FIT"

# Per-CCD STAR_FIT BinTableHDU column schema: (name, FITS format, numpy dtype).
STAR_FIT_COLUMNS = (
    ("X", "D", np.float64),
    ("Y", "D", np.float64),
    ("RA", "D", np.float64),
    ("DEC", "D", np.float64),
    ("SNR", "E", np.float32),
    ("MAG", "E", np.float32),
    ("Y_G1", "D", np.float64),
    ("Y_G2", "D", np.float64),
    ("Y_T", "D", np.float64),
    ("N_G1", "D", np.float64),
    ("N_G2", "D", np.float64),
    ("N_T", "D", np.float64),
    ("DG1_LOO", "D", np.float64),
    ("DG2_LOO", "D", np.float64),
    ("DT_LOO", "D", np.float64),
)

STAR_FIT_DTYPE = np.dtype([(name, dt) for name, _, dt in STAR_FIT_COLUMNS])
EXPOSURE_STAR_FIT_DTYPE = np.dtype(
    [(name, dt) for name, _, dt in STAR_FIT_COLUMNS] + [("CCD_NB", np.int32)]
)

_DEFAULT_OPTICS_NAME = DEFAULT_OPTICS_PRIOR_PATH.name


def make_star_fit_table(
    *,
    x: np.ndarray,
    y: np.ndarray,
    ra: np.ndarray,
    dec: np.ndarray,
    snr: np.ndarray,
    mag: np.ndarray,
    y_val: np.ndarray,
    n_var: np.ndarray,
    loo_shift: np.ndarray,
) -> np.ndarray:
    """Pack per-star fit arrays into a structured array with :data:`STAR_FIT_DTYPE`."""
    n = len(x)
    out = np.empty(n, dtype=STAR_FIT_DTYPE)
    out["X"] = np.asarray(x, dtype=np.float64)
    out["Y"] = np.asarray(y, dtype=np.float64)
    out["RA"] = np.asarray(ra, dtype=np.float64)
    out["DEC"] = np.asarray(dec, dtype=np.float64)
    out["SNR"] = np.asarray(snr, dtype=np.float32)
    out["MAG"] = np.asarray(mag, dtype=np.float32)
    y_arr = np.asarray(y_val, dtype=np.float64)
    n_arr = np.asarray(n_var, dtype=np.float64)
    s_arr = np.asarray(loo_shift, dtype=np.float64)
    out["Y_G1"], out["Y_G2"], out["Y_T"] = y_arr[:, 0], y_arr[:, 1], y_arr[:, 2]
    out["N_G1"], out["N_G2"], out["N_T"] = n_arr[:, 0], n_arr[:, 1], n_arr[:, 2]
    out["DG1_LOO"], out["DG2_LOO"], out["DT_LOO"] = s_arr[:, 0], s_arr[:, 1], s_arr[:, 2]
    return out


def make_kernel_meta(
    *,
    kernel: str,
    p_shape: Sequence[float],
    p_size: Sequence[float],
    has_reserve: bool,
    n_stars: int,
    shared_optics: bool = False,
    k_dyn: int = 16,
    poly_deg: int = 4,
    optics_file: str = "",
    eps: float = 1.0,
    t_ref: float = np.nan,
) -> dict:
    """Normalize exposure-level kernel metadata for the ``STAR_FIT`` header."""
    p_sh = np.asarray(p_shape, dtype=np.float64)
    p_sz = np.asarray(p_size, dtype=np.float64)
    if p_sh.shape != (7,) or p_sz.shape != (7,):
        raise ValueError(
            f"Expected 7-element p_shape and p_size, got {p_sh.shape} and {p_sz.shape}"
        )
    opt_name = ""
    if shared_optics:
        if not optics_file or Path(optics_file).name == _DEFAULT_OPTICS_NAME:
            opt_name = _DEFAULT_OPTICS_NAME
        else:
            opt_name = str(optics_file)
    return {
        "kernel": str(kernel),
        "p_shape": p_sh,
        "p_size": p_sz,
        "shared_optics": bool(shared_optics),
        "k_dyn": int(k_dyn),
        "poly_deg": int(poly_deg),
        "optics_file": opt_name,
        "has_reserve": bool(has_reserve),
        "n_stars": int(n_stars),
        "eps": float(eps),
        "t_ref": float(t_ref),
    }


def write_star_fit(
    hdul: fits.HDUList,
    table: np.ndarray,
    kernel_meta: Mapping,
    ccd: int,
) -> None:
    """Append or replace the ``STAR_FIT`` BinTableHDU in an open ``.psf`` HDUList."""
    if STAR_FIT_HDU in hdul:
        del hdul[STAR_FIT_HDU]
    cols = [
        fits.Column(name=name, format=fmt, array=np.asarray(table[name], dtype=dt))
        for name, fmt, dt in STAR_FIT_COLUMNS
    ]
    hdu = fits.BinTableHDU.from_columns(cols, name=STAR_FIT_HDU)
    hdr = hdu.header
    hdr["SF_CCD"] = (int(ccd), "MegaCam CCD id")
    hdr["SF_KERN"] = (str(kernel_meta["kernel"]), "Stage-2 GP kernel")
    p_sh = np.asarray(kernel_meta["p_shape"], dtype=np.float64)
    p_sz = np.asarray(kernel_meta["p_size"], dtype=np.float64)
    for i in range(7):
        hdr[f"SF_PS{i}"] = (float(p_sh[i]), f"Shape param {i}")
    for i in range(7):
        hdr[f"SF_PT{i}"] = (float(p_sz[i]), f"Size param {i}")
    shared = bool(kernel_meta.get("shared_optics", False))
    hdr["SF_OPT"] = (shared, "Shared 40-CCD optics prior")
    if shared:
        hdr["SF_KDYN"] = (int(kernel_meta.get("k_dyn", 16)), "Shared optics dyn modes")
        hdr["SF_PDEG"] = (int(kernel_meta.get("poly_deg", 4)), "Shared optics poly deg")
        opt_file = str(kernel_meta.get("optics_file") or _DEFAULT_OPTICS_NAME)
        hdr["SF_OFILE"] = (opt_file, "Shared optics prior file")
    hdr["SF_RSV"] = (bool(kernel_meta.get("has_reserve", True)), "Reserve held out")
    hdr["SF_NSTAR"] = (int(kernel_meta.get("n_stars", len(table))), "Exposure fitted stars")
    if "eps" in kernel_meta:
        hdr["SF_EPS"] = (float(kernel_meta["eps"]), "Star noise variance scale")
    t_ref = float(kernel_meta.get("t_ref", np.nan))
    if np.isfinite(t_ref) and t_ref > 0.0:
        hdr["SF_TREF"] = (t_ref, "Ref PSF size T [arcsec^2]")
    hdul.append(hdu)


def read_star_fit_header(header: fits.Header) -> dict:
    """Parse kernel metadata from a ``STAR_FIT`` FITS header."""
    p_shape = np.array([float(header[f"SF_PS{i}"]) for i in range(7)], dtype=np.float64)
    p_size = np.array([float(header[f"SF_PT{i}"]) for i in range(7)], dtype=np.float64)
    shared = bool(header.get("SF_OPT", False))
    return {
        "kernel": str(header["SF_KERN"]).strip(),
        "p_shape": p_shape,
        "p_size": p_size,
        "shared_optics": shared,
        "k_dyn": int(header.get("SF_KDYN", 16)),
        "poly_deg": int(header.get("SF_PDEG", 4)),
        "optics_file": str(header.get("SF_OFILE", _DEFAULT_OPTICS_NAME if shared else "")).strip(),
        "has_reserve": bool(header.get("SF_RSV", True)),
        "n_stars": int(header.get("SF_NSTAR", 0)),
        "eps": float(header.get("SF_EPS", 1.0)),
        "t_ref": float(header.get("SF_TREF", np.nan)),
    }


def kernel_meta_to_hdf5_attrs(kernel_meta: Mapping) -> dict:
    """Convert kernel metadata to HDF5 dataset attributes for ``psfex_stars/<exp>``."""
    shared = bool(kernel_meta.get("shared_optics", False))
    attrs = {
        "sf_kernel": str(kernel_meta["kernel"]),
        "sf_p_shape": np.asarray(kernel_meta["p_shape"], dtype=np.float64),
        "sf_p_size": np.asarray(kernel_meta["p_size"], dtype=np.float64),
        "sf_shared_optics": shared,
        "sf_has_reserve": bool(kernel_meta.get("has_reserve", True)),
        "sf_n_stars": int(kernel_meta.get("n_stars", 0)),
        "sf_eps": float(kernel_meta.get("eps", 1.0)),
    }
    t_ref = float(kernel_meta.get("t_ref", np.nan))
    if np.isfinite(t_ref) and t_ref > 0.0:
        attrs["sf_t_ref"] = t_ref
    if shared:
        attrs["sf_k_dyn"] = int(kernel_meta.get("k_dyn", 16))
        attrs["sf_poly_deg"] = int(kernel_meta.get("poly_deg", 4))
        attrs["sf_optics_file"] = str(kernel_meta.get("optics_file") or _DEFAULT_OPTICS_NAME)
    return attrs


def kernel_meta_from_hdf5_attrs(attrs: Mapping) -> dict:
    """Recover kernel metadata from HDF5 dataset attributes of ``psfex_stars/<exp>``."""
    kernel = attrs["sf_kernel"]
    if isinstance(kernel, bytes):
        kernel = kernel.decode("utf-8")
    shared = bool(attrs.get("sf_shared_optics", False))
    opt_file = attrs.get("sf_optics_file", _DEFAULT_OPTICS_NAME if shared else "")
    if isinstance(opt_file, bytes):
        opt_file = opt_file.decode("utf-8")
    return {
        "kernel": str(kernel),
        "p_shape": np.asarray(attrs["sf_p_shape"], dtype=np.float64),
        "p_size": np.asarray(attrs["sf_p_size"], dtype=np.float64),
        "shared_optics": shared,
        "k_dyn": int(attrs.get("sf_k_dyn", 16)),
        "poly_deg": int(attrs.get("sf_poly_deg", 4)),
        "optics_file": str(opt_file),
        "has_reserve": bool(attrs.get("sf_has_reserve", True)),
        "n_stars": int(attrs.get("sf_n_stars", 0)),
        "eps": float(attrs.get("sf_eps", 1.0)),
        "t_ref": float(attrs.get("sf_t_ref", np.nan)),
    }


def read_star_fit_exposure(
    psf_sources: Iterable[str | Path | fits.HDUList],
) -> tuple[np.ndarray, dict]:
    """Read and stack ``STAR_FIT`` tables across all CCD ``.psf`` files of one exposure.

    Parameters
    ----------
    psf_sources
        Paths to ``.psf`` files or open :class:`astropy.io.fits.HDUList` objects
        belonging to one exposure.

    Returns
    -------
    stars : numpy.ndarray
        Structured array with :data:`EXPOSURE_STAR_FIT_DTYPE`, ordered by CCD.
    kernel_meta : dict
        Exposure-level kernel name and hyperparameters from the ``STAR_FIT`` header.
    """
    chunks = []
    meta = None
    for src in psf_sources:
        close = not isinstance(src, fits.HDUList)
        hdul = fits.open(src, memmap=False) if close else src
        try:
            if STAR_FIT_HDU not in hdul:
                continue
            hdu = hdul[STAR_FIT_HDU]
            hdr = hdu.header
            if meta is None:
                meta = read_star_fit_header(hdr)
            ccd = (
                int(hdr["SF_CCD"])
                if "SF_CCD" in hdr
                else reg._ccd_id_from_path(str(src))
            )
            data = hdu.data
            n = len(data)
            block = np.empty(n, dtype=EXPOSURE_STAR_FIT_DTYPE)
            for name, _, dt in STAR_FIT_COLUMNS:
                block[name] = np.asarray(data[name], dtype=dt)
            block["CCD_NB"] = ccd
            chunks.append((ccd, block))
        finally:
            if close:
                hdul.close()
    if meta is None:
        raise ValueError("No STAR_FIT HDU found in the supplied .psf sources")
    chunks.sort(key=lambda item: item[0])
    stars = (
        np.concatenate([b for _, b in chunks])
        if chunks
        else np.empty(0, dtype=EXPOSURE_STAR_FIT_DTYPE)
    )
    return stars, meta


def _aniso_distance_np(
    xy_a: np.ndarray,
    xy_b: np.ndarray,
    log_theta: float,
    a1: float,
    a2: float,
) -> np.ndarray:
    """Exact NumPy equivalent of ``gp_kernel._aniso_distance``."""
    dx = xy_a[:, 0:1] - xy_b[None, :, 0]
    dy = xy_a[:, 1:2] - xy_b[None, :, 1]
    rho = np.sqrt(a1 * a1 + a2 * a2 + 1e-16)
    ch = np.cosh(rho)
    sh_over_rho = np.sinh(rho) / rho if rho > 1e-6 else 1.0 + rho * rho / 6.0
    m00 = ch + sh_over_rho * a1
    m11 = ch - sh_over_rho * a1
    m01 = sh_over_rho * a2
    q = m00 * dx * dx + 2.0 * m01 * dx * dy + m11 * dy * dy
    return np.sqrt(np.maximum(q, 0.0) + 1e-14) * np.exp(-log_theta)


def _atm_kernel_np(s: np.ndarray, amp: float, kernel: str) -> np.ndarray:
    """Exact NumPy equivalent of ``gp_kernel._atm_kernel``."""
    a2 = amp * amp
    k = kernel.replace("aniso_", "")
    if k == "exp":
        return a2 * np.exp(-s)
    if k == "vonkarman":
        u = np.maximum(s, 0.0)
        return a2 * np.power(1.0 + (u / 2.2) ** 2, -1.0 / 3.0) * np.exp(-0.5 * u)
    if k == "matern32":
        u = np.sqrt(3.0) * s
        return a2 * (1.0 + u) * np.exp(-u)
    if k == "matern52":
        u = np.sqrt(5.0) * s
        return a2 * (1.0 + u + u * u / 3.0) * np.exp(-u)
    raise ValueError(f"Unknown kernel {kernel!r}")


def _resolve_optics_prior_path(
    optics_file: str,
    override: Optional[str | Path],
) -> Optional[Path]:
    if override is not None:
        return Path(override)
    if not optics_file or Path(optics_file).name == _DEFAULT_OPTICS_NAME:
        return DEFAULT_OPTICS_PRIOR_PATH
    cand = Path(optics_file)
    if cand.is_file():
        return cand
    return DEFAULT_OPTICS_PRIOR_PATH


def _invert_covariance(C: np.ndarray, *, jitter: float) -> np.ndarray:
    """Exact inverse of symmetric positive-definite ``C`` via Jacobi-scaled Cholesky."""
    n = C.shape[0]
    C_sym = 0.5 * (C + C.T)
    if jitter == 0.0:
        c_fac = cho_factor(C_sym, lower=True)
        L_inv = solve_triangular(c_fac[0], np.eye(n, dtype=np.float64), lower=True)
        return L_inv.T @ L_inv
    d = np.sqrt(np.maximum(np.diag(C_sym), 1e-18))
    C_sc = (C_sym / d[:, None]) / d[None, :]
    C_sc = 0.5 * (C_sc + C_sc.T) + jitter * np.eye(n, dtype=np.float64)
    L_sc = np.linalg.cholesky(C_sc)
    L_sc_inv = solve_triangular(L_sc, np.eye(n, dtype=np.float64), lower=True)
    Z = L_sc_inv / d[None, :]
    return Z.T @ Z


def rebuild_exposure_precision(
    stars,
    kernel_meta: Mapping,
    *,
    size_units: str = "relative",
    t_scale: Optional[np.ndarray | float] = None,
    optics_prior_path: Optional[str | Path] = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Rebuild ``(P, u)`` of an exposure's galaxies' fit from ``STAR_FIT`` alone.

    For each component ``c in (0: g1, 1: g2, 2: size)``,
    ``P[c] = (K_c + diag(N_c))^{-1}`` and ``u[c] = P[c] @ y_c``, using the
    diagonal of each star's noise matrix. Works for ``joint_stars`` (``exp``),
    ``stack5`` (``aniso_exp``), ``stack5_shared_optics`` (``aniso_vonkarman``
    with shared 40-CCD optics prior), and all other Stage-2 GP kernels.

    MegaCam top-row CCDs are rotated 180 deg relative to bottom-row CCDs
    (``det(J) > 0`` on all 40 CCDs), so ``(g1, g2)`` in the focal-plane frame
    already share the sign of the catalogue's sky-frame ``HSM_G1``/``HSM_G2``
    on every chip.

    Parameters
    ----------
    stars
        Structured array (from :func:`read_star_fit_exposure` or an HDF5
        ``psfex_stars/<exp>`` dataset) or mapping with ``CCD_NB``, ``X``, ``Y``,
        ``Y_G1``, ``Y_G2``, ``Y_T``, ``N_G1``, ``N_G2``, ``N_T``.
    kernel_meta
        Kernel metadata dict (from :func:`read_star_fit_header`,
        :func:`read_star_fit_exposure`, or :func:`kernel_meta_from_hdf5_attrs`).
        If an HDF5 ``attrs`` mapping carrying ``sf_kernel`` is passed directly,
        it is decoded automatically.
    size_units : {"relative", "T"}, optional
        Units for component 2. ``"relative"`` (default) keeps the fit's own
        dimensionless ``ln T`` / ``dT/T`` units. ``"T"`` rescales component 2
        by ``t_scale`` (or ``kernel_meta["t_ref"]`` [arcsec^2]) so that
        ``left_out_shift(P, u, i, m)[2]`` is in ``HSM_T`` [arcsec^2] units.
    t_scale : float or numpy.ndarray, optional
        Per-star or scalar PSF size [arcsec^2] used when ``size_units="T"``.
        Defaults to ``kernel_meta["t_ref"]``.
    optics_prior_path
        Optional override path to the shared 40-CCD optics prior ``.npz``
        (defaults to the bundled ``megacam_optics_prior.npz``).

    Returns
    -------
    P : numpy.ndarray
        Inverse covariance matrices, shape ``(3, N, N)``.
    u : numpy.ndarray
        Precision-weighted data vectors ``P y``, shape ``(3, N)``.
    """
    if "sf_kernel" in kernel_meta and "kernel" not in kernel_meta:
        kernel_meta = kernel_meta_from_hdf5_attrs(kernel_meta)
    if size_units not in ("relative", "T"):
        raise ValueError(f"size_units must be 'relative' or 'T', got {size_units!r}")

    ccd = np.asarray(stars["CCD_NB"], dtype=np.int32)
    n = len(ccd)
    if n == 0:
        return np.empty((3, 0, 0), dtype=np.float64), np.empty((3, 0), dtype=np.float64)

    pos = np.column_stack([stars["X"], stars["Y"]]).astype(np.float64)
    u_loc, v_loc = reg.ccd_coordinates(pos)
    top = np.fromiter((reg.is_top_ccd(int(c)) for c in ccd), dtype=bool, count=n)
    sign = np.where(top, -1.0, 1.0)
    u_fp = sign * u_loc
    v_fp = sign * v_loc
    centers = np.array([reg.ccd_center_fp(int(c)) for c in ccd], dtype=np.float64)
    fx = centers[:, 0] + u_fp * reg.LX
    fy = centers[:, 1] + v_fp * reg.LY
    xy = np.column_stack([fx, fy]) * ARCMIN
    modes = reg.ortho_design(u_fp, v_fp)

    shared_optics = bool(kernel_meta.get("shared_optics", False))
    if shared_optics:
        opt_path = _resolve_optics_prior_path(
            str(kernel_meta.get("optics_file", "")), optics_prior_path
        )
        prior = load_optics_prior(opt_path)
        _, poly3 = build_optics_basis(
            prior,
            ccd,
            u_fp,
            v_fp,
            fx,
            fy,
            k_dyn=int(kernel_meta.get("k_dyn", 16)),
            poly_deg=int(kernel_meta.get("poly_deg", 4)),
        )
    else:
        poly = reg.focal_plane_poly(fx, fy) * reg.JOINT_FP_RMS
        poly3 = (poly, poly, poly)

    kernel = str(kernel_meta["kernel"])
    p_shape = np.asarray(kernel_meta["p_shape"], dtype=np.float64)
    p_size = np.asarray(kernel_meta["p_size"], dtype=np.float64)
    same = (ccd[:, None] == ccd[None, :]).astype(np.float64)
    # Plain isotropic star_field ("exp") uses exact hypot distance and unjittered Cholesky;
    # JAX Stage-2 kernels match gp_kernel._aniso_distance and _jacobi_cholesky(jitter=1e-11).
    is_star_field_exp = (kernel == "exp") and not shared_optics
    jitter = 0.0 if is_star_field_exp else 1e-11

    def _build_k(poly_c: np.ndarray, params: np.ndarray) -> np.ndarray:
        c, l, q, amp = np.exp(params[:4])
        rms2 = np.array([c * c, l * l, l * l, q * q, q * q, q * q], dtype=np.float64)
        K = poly_c @ poly_c.T + same * ((modes * rms2[None, :]) @ modes.T)
        if is_star_field_exp:
            dist = np.hypot(xy[:, 0:1] - xy[None, :, 0], xy[:, 1:2] - xy[None, :, 1])
            K = K + (amp * amp) * np.exp(-dist * np.exp(-params[4]))
        else:
            s = _aniso_distance_np(xy, xy, float(params[4]), float(params[5]), float(params[6]))
            K = K + _atm_kernel_np(s, float(amp), kernel)
        return K

    K0 = _build_k(poly3[0], p_shape)
    K1 = _build_k(poly3[1], p_shape) if shared_optics else K0
    K2 = _build_k(poly3[2], p_size)

    y_cols = (stars["Y_G1"], stars["Y_G2"], stars["Y_T"])
    n_cols = (stars["N_G1"], stars["N_G2"], stars["N_T"])
    P = np.empty((3, n, n), dtype=np.float64)
    u = np.empty((3, n), dtype=np.float64)
    for comp, (K_c, y_c, n_c) in enumerate(zip((K0, K1, K2), y_cols, n_cols)):
        y_vec = np.asarray(y_c, dtype=np.float64)
        n_vec = np.maximum(np.asarray(n_c, dtype=np.float64), 1e-12)
        C = K_c + np.diag(n_vec)
        P_c = _invert_covariance(C, jitter=jitter)
        P[comp] = P_c
        u[comp] = P_c @ y_vec

    if size_units == "T":
        t_ref = float(kernel_meta.get("t_ref", np.nan))
        if t_scale is None:
            if not (np.isfinite(t_ref) and t_ref > 0.0):
                raise ValueError(
                    "size_units='T' requires t_scale or a positive t_ref in kernel_meta"
                )
            s = np.full(n, t_ref, dtype=np.float64)
        else:
            s = np.broadcast_to(np.asarray(t_scale, dtype=np.float64), (n,)).copy()
            bad = ~(np.isfinite(s) & (s > 0.0))
            if np.any(bad):
                if np.isfinite(t_ref) and t_ref > 0.0:
                    s[bad] = t_ref
                elif np.any(~bad):
                    s[bad] = float(np.median(s[~bad]))
                else:
                    raise ValueError("No valid positive PSF sizes to scale component 2")
        P[2] /= s[:, None] * s[None, :]
        u[2] /= s
    return P, u


def load_exposure_fit(
    stars,
    kernel_meta: Mapping,
    *,
    cat_ccd: Optional[np.ndarray] = None,
    cat_x: Optional[np.ndarray] = None,
    cat_y: Optional[np.ndarray] = None,
    cat_t_star: Optional[np.ndarray] = None,
    cat_rows: Optional[np.ndarray] = None,
    match_tol_px: float = 0.5,
    optics_prior_path: Optional[str | Path] = None,
) -> dict:
    """Assemble ``{ra, dec, row, P, u}`` for one exposure, ready for
    ``shear_psf_leakage.left_out.ExposureFit``.

    Matches each fitted star to the exposure's star-catalogue rows by CCD and
    pixel position ``(X, Y)`` (setting ``row = -1`` where unmatched), and
    scales component 2 of ``(P, u)`` into the catalogue's ``HSM_T`` [arcsec^2]
    units using ``cat_t_star`` (falling back to ``SF_TREF``).
    """
    from scipy.spatial import cKDTree

    if "sf_kernel" in kernel_meta and "kernel" not in kernel_meta:
        kernel_meta = kernel_meta_from_hdf5_attrs(kernel_meta)

    ra = np.asarray(stars["RA"], dtype=np.float64)
    dec = np.asarray(stars["DEC"], dtype=np.float64)
    ccd = np.asarray(stars["CCD_NB"], dtype=np.int32)
    x = np.asarray(stars["X"], dtype=np.float64)
    y = np.asarray(stars["Y"], dtype=np.float64)
    n = len(ccd)

    row = np.full(n, -1, dtype=np.int64)
    t_scale = None
    if cat_ccd is not None and cat_x is not None and cat_y is not None:
        c_ccd = np.asarray(cat_ccd, dtype=np.int32)
        c_xy = np.column_stack([cat_x, cat_y]).astype(np.float64)
        c_row_ids = (
            np.arange(len(c_ccd), dtype=np.int64)
            if cat_rows is None
            else np.asarray(cat_rows, dtype=np.int64)
        )
        for c in np.unique(ccd):
            sf_i = np.flatnonzero(ccd == c)
            cat_i = np.flatnonzero(c_ccd == c)
            if len(cat_i) == 0:
                continue
            dist, idx = cKDTree(c_xy[cat_i]).query(np.column_stack([x[sf_i], y[sf_i]]))
            hit = dist < match_tol_px
            row[sf_i[hit]] = c_row_ids[cat_i[idx[hit]]]
        if cat_t_star is not None:
            t_arr = np.asarray(cat_t_star, dtype=np.float64)
            t_scale = np.full(n, np.nan, dtype=np.float64)
            matched = row >= 0
            if np.any(matched):
                if cat_rows is None:
                    t_scale[matched] = t_arr[row[matched]]
                else:
                    # Map matched local indices when cat_rows holds global catalogue indices
                    for c in np.unique(ccd):
                        sf_i = np.flatnonzero(ccd == c)
                        cat_i = np.flatnonzero(c_ccd == c)
                        if len(cat_i) == 0:
                            continue
                        dist, idx = cKDTree(c_xy[cat_i]).query(
                            np.column_stack([x[sf_i], y[sf_i]])
                        )
                        hit = dist < match_tol_px
                        t_scale[sf_i[hit]] = t_arr[cat_i[idx[hit]]]

    t_ref = float(kernel_meta.get("t_ref", np.nan))
    use_t = (t_scale is not None and np.any(np.isfinite(t_scale) & (t_scale > 0))) or (
        np.isfinite(t_ref) and t_ref > 0
    )
    P, u = rebuild_exposure_precision(
        stars,
        kernel_meta,
        size_units="T" if use_t else "relative",
        t_scale=t_scale,
        optics_prior_path=optics_prior_path,
    )
    return dict(ra=ra, dec=dec, row=row, P=P, u=u)


def pair_out_residuals(P: np.ndarray, u: np.ndarray) -> np.ndarray:
    """Pair-out second-stage residuals ``E[c, i, j]`` with stars ``i`` and ``j``
    both removed from the fit, for each component ``c``."""
    d = np.diagonal(P, axis1=1, axis2=2)
    det = d[:, :, None] * d[:, None, :] - P * P
    idx = np.arange(P.shape[1])
    det[:, idx, idx] = 1.0
    return (d[:, None, :] * u[:, :, None] - P * u[:, None, :]) / det
