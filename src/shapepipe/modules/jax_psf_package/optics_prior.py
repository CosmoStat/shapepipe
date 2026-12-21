"""Shared 40-CCD MegaCam optical prior for reduced-DOF Stage-2 JAX pixel PSF.

Provides a static 40-CCD degree-2 optical surface plus leading coupled 40-CCD
dynamic optical eigenmodes learned across UNIONS exposures. Each exposure fits
a single scalar amplitude for the static surface (capturing 1/T seeing dilution
and focus shifts), the leading coupled dynamic optical eigenmodes, a smooth
degree-4 global focal-plane polynomial, and shrunk linear-only per-CCD residual
terms, leaving the cross-CCD GP to model atmospheric turbulence cleanly.
"""

from pathlib import Path
from typing import Optional

import numpy as np

from shapepipe.modules.psfex_reg_package import psfex_reg as R

N_CCDS_FULL: int = 40
DEFAULT_OPTICS_PRIOR_PATH: Path = Path(__file__).with_name("megacam_optics_prior.npz")

_OPTICS_PRIOR_CACHE: dict[str, dict] = {}


def load_optics_prior(path: Optional[str | Path] = None) -> dict:
    """Load and cache a MegaCam shared 40-CCD optics prior ``.npz``."""
    resolved = Path(path) if path else DEFAULT_OPTICS_PRIOR_PATH
    key = str(resolved.resolve())
    if key in _OPTICS_PRIOR_CACHE:
        return _OPTICS_PRIOR_CACHE[key]
    if not resolved.is_file():
        raise FileNotFoundError(f"MegaCam optics prior file not found: {resolved}")
    with np.load(resolved, allow_pickle=False) as npz:
        data = {k: np.asarray(npz[k], dtype=np.float64) for k in npz.files}
    _OPTICS_PRIOR_CACHE[key] = data
    return data


def fp_poly_design(
    fx: np.ndarray,
    fy: np.ndarray,
    deg: int,
    *,
    include_const: bool = True,
) -> np.ndarray:
    """Normalized MegaCam focal-plane polynomial design matrix up to total degree ``deg``."""
    xn = (np.asarray(fx, dtype=np.float64) - R.XC) / 1.0e4
    yn = np.asarray(fy, dtype=np.float64) / 1.0e4
    start = 0 if include_const else 1
    cols = []
    for d in range(start, deg + 1):
        for i in range(d + 1):
            j = d - i
            cols.append((xn**i) * (yn**j))
    return np.column_stack(cols)


def eval_static_deg2(
    prior: dict,
    ccd: np.ndarray,
    u_fp: np.ndarray,
    v_fp: np.ndarray,
) -> np.ndarray:
    """Evaluate the static 40-CCD degree-2 optical surface ``(N, 3)`` for ``(g1, g2, ln T)``."""
    d2 = R.ortho_design(u_fp, v_fp)
    coef = prior["static_coef_deg2"]  # (40, 6, 3)
    return np.einsum("ni,nij->nj", d2, coef[np.asarray(ccd, dtype=np.int32)])


def build_optics_basis(
    prior: dict,
    ccd: np.ndarray,
    u_fp: np.ndarray,
    v_fp: np.ndarray,
    fx: np.ndarray,
    fy: np.ndarray,
    *,
    k_dyn: int = 16,
    poly_deg: int = 4,
    const_rms: float = 0.1,
    static_scale_rms: float = 0.6,
    poly_rms: float = 0.015,
) -> tuple[np.ndarray, np.ndarray]:
    """Build static mean ``(N, 3)`` and component-specific optics basis ``(3, N, M)``.

    Each component ``c in (g1, g2, ln T)`` gets the weighted design matrix ``Phi_c``
    whose columns are ``[const, scalable_static, dyn_1..dyn_K, fp_poly_1..poly_P]``
    so the optical prior covariance is ``Phi_c @ Phi_c.T``.
    """
    ccd_i = np.asarray(ccd, dtype=np.int32)
    n = len(ccd_i)
    d2 = R.ortho_design(u_fp, v_fp)
    static_3 = np.einsum("ni,nij->nj", d2, prior["static_coef_deg2"][ccd_i])
    const_col = np.full((n, 1), float(const_rms), dtype=np.float64)
    p_cols = fp_poly_design(fx, fy, poly_deg, include_const=False) * float(poly_rms) if poly_deg > 0 else None

    phi_list = []
    for comp, name in enumerate(("g1", "g2", "t")):
        evals = np.maximum(prior[f"eig_val_{name}"][:k_dyn], 1e-10)
        evecs = prior[f"eig_vec_{name}"][:, :k_dyn].reshape(N_CCDS_FULL, 6, k_dyn)
        dyn = np.einsum("nm,nmk->nk", d2, evecs[ccd_i]) * np.sqrt(evals)[None, :]
        parts = [const_col, static_3[:, comp : comp + 1] * float(static_scale_rms), dyn]
        if p_cols is not None:
            parts.append(p_cols)
        phi_list.append(np.hstack(parts))
    return static_3, np.stack(phi_list, axis=0)


def residual_ccd_rms(
    prior: dict,
    *,
    k_dyn: int = 16,
    scale: float = 0.4,
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Return shrunk linear-only per-CCD residual RMS ``(c, l, 0)`` for shape and size."""
    key_k = k_dyn if f"ccd_res_k{k_dyn}_g1" in prior else 16
    g1 = prior[f"ccd_res_k{key_k}_g1"]
    g2 = prior[f"ccd_res_k{key_k}_g2"]
    sz = prior[f"ccd_res_k{key_k}_t"]
    sh_c = 0.5 * (float(g1[0]) + float(g2[0])) * float(scale)
    sh_l = 0.5 * (float(g1[1]) + float(g2[1])) * float(scale)
    sz_c = float(sz[0]) * float(scale)
    sz_l = float(sz[1]) * float(scale)
    # Zero quadratic per-CCD jump variance (1e-7 avoids log(0) in GP hyperparameter vectors)
    return (max(sh_c, 1e-7), max(sh_l, 1e-7), 1e-7), (max(sz_c, 1e-7), max(sz_l, 1e-7), 1e-7)


def prepare_stage2_optics_context(
    prior: dict,
    *,
    ccd_tr: np.ndarray,
    u_tr: np.ndarray,
    v_tr: np.ndarray,
    fx_tr: np.ndarray,
    fy_tr: np.ndarray,
    ccd_te: np.ndarray,
    u_te: np.ndarray,
    v_te: np.ndarray,
    fx_te: np.ndarray,
    fy_te: np.ndarray,
    k_dyn: int = 16,
    poly_deg: int = 4,
    static_scale_rms: float = 0.6,
    poly_rms: float = 0.015,
    ccd_res_scale: float = 0.4,
) -> dict:
    """Assemble the Stage-2 shared-optics context consumed by ``solve_stage2_fisher_gp``."""
    static_tr, phi_tr = build_optics_basis(
        prior, ccd_tr, u_tr, v_tr, fx_tr, fy_tr,
        k_dyn=k_dyn, poly_deg=poly_deg, static_scale_rms=static_scale_rms, poly_rms=poly_rms,
    )
    static_te, phi_te = build_optics_basis(
        prior, ccd_te, u_te, v_te, fx_te, fy_te,
        k_dyn=k_dyn, poly_deg=poly_deg, static_scale_rms=static_scale_rms, poly_rms=poly_rms,
    )
    ccd_sh, ccd_sz = residual_ccd_rms(prior, k_dyn=k_dyn, scale=ccd_res_scale)
    return dict(
        static_tr=static_tr,
        static_te=static_te,
        phi_tr=phi_tr,
        phi_te=phi_te,
        ccd_rms_shape=ccd_sh,
        ccd_rms_size=ccd_sz,
    )
