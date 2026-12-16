"""PSFEX REGULARIZATION.

Gram-matrix Ridge and focal-plane Empirical-Bayes regularization of per-CCD
PSFEx degree-2 polynomial basis models.

Each CCD's PSFEx degree-2 basis ``B`` (monomials ``[1, x, x^2, y, x*y, y^2]``
in PSFEx-scaled coordinates) is transformed to the unit-variance orthonormal
Legendre basis on ``[-1, 1]^2`` over the CCD:

    psi(u, v) = [1, sqrt(3)*u, sqrt(3)*v, sqrt(5)*P2(u), 3*u*v, sqrt(5)*P2(v)]

Using the exact accepted training stars (``FLAGS_PSF == 0``) from ``psfex_cat``
to form the ``6 x 6`` Gram matrix ``G = Psi^T Psi`` (where ``G ~= N_star * I``
for uniform stars), the regularized basis solves:

    (G + Lambda) L_reg = G L_raw + Lambda L_prior

with ``Lambda = diag(0, lambda_lin, lambda_lin, lambda_quad, lambda_quad, lambda_quad)``.
Setting ``lambda_lin`` and ``lambda_quad`` in effective training-star units
adapts automatically to both star count and spatial sampling gaps (e.g.
bright-star mask holes near CCD corners) while re-centering the piston on
the accepted stars.
"""

import json
import math
import os
import re
import time
from pathlib import Path

import numpy as np
from astropy.io import fits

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


def gram_local_to_global(gram, ccd):
    """Transform 6x6 Gram matrix from local CCD frame to focal-plane frame."""
    if not is_top_ccd(ccd):
        return gram.copy()
    signs = np.array([1.0, -1.0, -1.0, 1.0, 1.0, 1.0])
    return (signs[:, None] * gram) * signs[None, :]


def fit_focal_plane_quad_prior(ccd_L_glob, ccd_G_glob, fp_degree=1, ridge=1e-6):
    """Fit a smooth focal-plane polynomial of degree ``fp_degree`` to per-CCD
    quadratic modes ``L[3:6]``, weighted by quadratic Fisher precision
    ``1 / tr(G_QQ^{-1})``.
    """
    sx, sy = 12000.0, 10000.0
    terms = [
        (p, q)
        for d in range(fp_degree + 1)
        for p in range(d, -1, -1)
        for q in [d - p]
    ]
    ccds = sorted(ccd_L_glob.keys())
    if len(ccds) < len(terms):
        ny, nx = next(iter(ccd_L_glob.values())).shape[1:]
        return {c: np.zeros((3, ny, nx), dtype=np.float64) for c in ccds}

    ny, nx = next(iter(ccd_L_glob.values())).shape[1:]
    A = np.array(
        [
            [
                ((ccd_center_fp(c)[0] / sx) ** p) * ((ccd_center_fp(c)[1] / sy) ** q)
                for (p, q) in terms
            ]
            for c in ccds
        ],
        dtype=np.float64,
    )
    weights = []
    for c in ccds:
        G_inv = np.linalg.inv(ccd_G_glob[c] + 1e-6 * np.eye(6))
        tr_var_q = float(np.trace(G_inv[3:6, 3:6]))
        weights.append(1.0 / max(tr_var_q, 1e-6))
    sw = np.sqrt(np.asarray(weights, dtype=np.float64))

    Aw = A * sw[:, None]
    Y = np.array([ccd_L_glob[c][3:6].ravel() for c in ccds], dtype=np.float64)
    coeffs = np.linalg.solve(
        Aw.T @ Aw + ridge * np.eye(len(terms)), Aw.T @ (Y * sw[:, None])
    )
    pred = A @ coeffs
    return {c: pred[i].reshape(3, ny, nx) for i, c in enumerate(ccds)}


def fit_global_focal_plane_prior(
    ccd_L_glob,
    ccd_n_acc,
    ccd_chi2=None,
    fp_degree=6,
    fp_const_degree=6,
    ridge=1e-3,
    grid_n=5,
    min_fit_ccds=6,
    fit_max_chi2=2.5,
):
    """Fit a continuous degree-``fp_degree`` 2D focal-plane polynomial across all
    valid CCDs of an exposure using Frisch-Waugh-Lovell per-CCD piston centering
    for linear and quadratic modes ``L_prior[1:6]``, and a degree-``fp_const_degree``
    focal-plane polynomial at CCD centers for the constant mode ``L_prior[0]``.

    Centering both design and stamps within each CCD eliminates per-CCD constant
    focus-height pistons from the linear/quadratic surface fit, while the CCD-center
    polynomial supplies a smooth constant-mode prior whose degree caps automatically
    below ``len(fit_ccds) - 4`` so sparse-CCD exposures remain overdetermined.
    """
    ccds = sorted(ccd_L_glob.keys())
    ny, nx = next(iter(ccd_L_glob.values())).shape[1:]
    if len(ccds) < min_fit_ccds:
        return {
            c: np.concatenate(
                [
                    np.asarray(ccd_L_glob[c][:1], dtype=np.float64),
                    np.zeros((5, ny, nx), dtype=np.float64),
                ],
                axis=0,
            )
            for c in ccds
        }

    if ccd_chi2 is not None:
        fit_ccds = [c for c in ccds if ccd_chi2[c] <= fit_max_chi2]
        if len(fit_ccds) < min_fit_ccds:
            fit_ccds = ccds
    else:
        fit_ccds = ccds

    ug, vg = np.meshgrid(
        np.linspace(-0.84, 0.84, grid_n),
        np.linspace(-0.84, 0.84, grid_n),
    )
    ug_f, vg_f = ug.ravel(), vg.ravel()
    psi_g = ortho_design(ug_f, vg_f)
    pinv_psi = np.linalg.pinv(psi_g)

    terms = [
        (i, d - i)
        for d in range(1, fp_degree + 1)
        for i in range(d + 1)
    ]
    sx, sy = 11500.0, 10000.0
    fp_X_list, fp_Y_list, fp_wts = [], [], []
    ccd_X = {}

    for c in ccds:
        cx, cy = ccd_center_fp(c)
        ux = (cx + LX * ug_f) / sx
        vy = (cy + LY * vg_f) / sy
        Xc = np.column_stack([(ux**p) * (vy**q) for (p, q) in terms])
        ccd_X[c] = Xc
        if c not in fit_ccds:
            continue
        st = np.tensordot(psi_g, ccd_L_glob[c], axes=(1, 0))
        Yc = st.reshape(len(ug_f), -1)
        fp_X_list.append(Xc - Xc.mean(axis=0, keepdims=True))
        fp_Y_list.append(Yc - Yc.mean(axis=0, keepdims=True))
        fp_wts.append(np.full(len(ug_f), max(float(ccd_n_acc[c]), 1.0), dtype=np.float64))

    X_fp = np.concatenate(fp_X_list, axis=0)
    Y_fp = np.concatenate(fp_Y_list, axis=0)
    w_fp = np.concatenate(fp_wts)
    w_fp /= np.mean(w_fp)
    Xw = X_fp * w_fp[:, None]
    n_terms = X_fp.shape[1]
    C_fp = np.linalg.solve(
        X_fp.T @ Xw + ridge * np.eye(n_terms), Xw.T @ Y_fp
    ).reshape(n_terms, ny, nx)

    # Fit smooth focal-plane polynomial to per-CCD constant stamps L[0] at CCD centers.
    eff_cdeg = max(int(fp_const_degree), 0)
    while eff_cdeg > 0 and ((eff_cdeg + 1) * (eff_cdeg + 2) // 2) > max(len(fit_ccds) - 4, 1):
        eff_cdeg -= 1
    c_terms = [
        (i, d - i)
        for d in range(0, eff_cdeg + 1)
        for i in range(d + 1)
    ]
    c_pred = {}
    if len(fit_ccds) >= len(c_terms):
        Ac_fit = np.array(
            [
                [((ccd_center_fp(c)[0] / sx) ** p) * ((ccd_center_fp(c)[1] / sy) ** q) for (p, q) in c_terms]
                for c in fit_ccds
            ],
            dtype=np.float64,
        )
        Yc_fit = np.array([ccd_L_glob[c][0].ravel() for c in fit_ccds], dtype=np.float64)
        wc_fit = np.array([max(float(ccd_n_acc[c]), 1.0) for c in fit_ccds], dtype=np.float64)
        wc_fit /= np.mean(wc_fit)
        Awc = Ac_fit * wc_fit[:, None]
        reg_c = ridge * np.eye(len(c_terms))
        reg_c[0, 0] = 0.0  # preserve exposure-mean constant stamp flux
        C_const = np.linalg.solve(Ac_fit.T @ Awc + reg_c, Awc.T @ Yc_fit)
        for c in ccds:
            cx, cy = ccd_center_fp(c)
            row = np.array([((cx / sx) ** p) * ((cy / sy) ** q) for (p, q) in c_terms], dtype=np.float64)
            c_pred[c] = (row @ C_const).reshape(ny, nx)

    priors = {}
    for c in ccds:
        fp_grid = np.tensordot(ccd_X[c], C_fp, axes=(1, 0))
        p_c = (pinv_psi @ fp_grid.reshape(len(ug_f), -1)).reshape(6, ny, nx)
        p_c[0] = c_pred[c] if c in c_pred else ccd_L_glob[c][0].copy()
        priors[c] = p_c
    return priors


def gram_ridge_regularize(
    L_glob, G_glob, prior, lambda_quad, lambda_lin=0.0, lambda_const=0.0
):
    """Apply exact Gram-matrix Ridge regularization to constant, linear, and quadratic subspaces.

    Solves ``(G + Lambda) L_reg = G L_glob + Lambda L_prior`` with
    ``Lambda = diag(lambda_const, lambda_lin, lambda_lin, lambda_quad, lambda_quad, lambda_quad)``.
    ``prior`` may have shape ``(3, ny, nx)`` (quadratic modes only) or ``(6, ny, nx)``
    (full Legendre modes; piston ``[0]`` is unpenalized when ``lambda_const <= 0``). For
    ``math.isinf(lambda_quad)`` or ``lambda_quad >= 1e9`` with ``lambda_lin == 0`` and
    ``lambda_const == 0``, pins the quadratic modes exactly to the quadratic prior and
    re-optimizes the constant and linear modes on ``G_glob``.
    """
    ny, nx = L_glob.shape[1:]
    L_flat = L_glob.reshape(6, -1)
    if prior.shape[0] == 3:
        Q_flat = prior.reshape(3, -1)
        P_flat = np.vstack([L_flat[:3], Q_flat])
        lam0 = 0.0
    elif prior.shape[0] == 6:
        P_flat = prior.reshape(6, -1).copy()
        lam0 = max(float(lambda_const), 0.0)
        if lam0 <= 0.0:
            P_flat[0] = L_flat[0]
        Q_flat = P_flat[3:6]
    else:
        raise ValueError(f"Expected prior leading dim 3 or 6, got {prior.shape}")

    if (math.isinf(lambda_quad) or lambda_quad >= 1e9) and lambda_lin <= 0.0 and lam0 <= 0.0:
        # Exact constrained limit: L_reg[3:6] = Q_prior,
        # G_LL L_reg[:3] + G_LQ Q_prior = G_LL L_raw[:3] + G_LQ L_raw[3:6]
        G_ll = G_glob[:3, :3]
        G_lq = G_glob[:3, 3:6]
        dQ = L_flat[3:6] - Q_flat
        L_lin = L_flat[:3] + np.linalg.lstsq(G_ll, G_lq @ dQ, rcond=None)[0]
        return np.vstack([L_lin, Q_flat]).reshape(6, ny, nx)

    Lam = np.diag(
        [
            lam0,
            float(lambda_lin),
            float(lambda_lin),
            float(lambda_quad),
            float(lambda_quad),
            float(lambda_quad),
        ]
    )
    rhs = G_glob @ L_flat + Lam @ P_flat
    return np.linalg.solve(G_glob + Lam, rhs).reshape(6, ny, nx)


def _exp_ccd_from_path(path):
    """Extract (exposure_id, integer CCD number) from ``...-<exp>-<ccd>.<ext>``."""
    m = re.search(r"-(\d+)-(\d+)\.[^.]+$", os.path.basename(path))
    if m is not None:
        return m.group(1), int(m.group(2))
    m_ccd = re.search(r"-(\d+)\.[^.]+$", os.path.basename(path))
    if m_ccd is None:
        raise ValueError(f"Cannot parse CCD id from filename {path}")
    return None, int(m_ccd.group(1))


def _ccd_id_from_path(path):
    """Extract integer CCD number from ``...-<exp>-<ccd>.<ext>``."""
    return _exp_ccd_from_path(path)[1]


def _load_gram_from_psfex_cat(cat_path, gram_weight_mode="unweighted", psf_accuracy=0.01):
    """Read accepted star positions (FLAGS_PSF == 0) from psfex_cat -> (6x6 local Gram, n_acc, n_eff).

    When ``gram_weight_mode == 'snr2'`` and ``SNR_PSF`` is present in ``LDAC_OBJECTS``,
    weights each accepted star by PSFEx's inverse-variance weight proxy
    ``w_i = SNR_i^2 / (1 + (psf_accuracy * SNR_i)^2)`` scaled to Kish effective
    star count ``N_eff = (sum w)^2 / sum w^2``.
    """
    if gram_weight_mode not in ("unweighted", "snr2"):
        raise ValueError(f"Unsupported gram_weight_mode={gram_weight_mode!r}")
    with fits.open(cat_path) as hdul:
        data = hdul["LDAC_OBJECTS"].data
        ok = data["FLAGS_PSF"] == 0
        n_ok = int(np.sum(ok))
        if n_ok < 6:
            return None, n_ok, 0.0
        vc = np.asarray(data["VECTOR_CONTEXT"][ok], dtype=np.float64)
        tu = (vc[:, 0] - XC) / LX
        tv = (vc[:, 1] - YC) / LY
        psi = ortho_design(tu, tv)
        if gram_weight_mode == "snr2" and "SNR_PSF" in data.columns.names:
            snr = np.asarray(data["SNR_PSF"][ok], dtype=np.float64)
            valid = np.isfinite(snr) & (snr > 0.0)
            if np.any(valid):
                med_snr = float(np.median(snr[valid]))
                snr = np.where(valid, np.clip(snr, 1.0, 1e4), med_snr)
                a = max(float(psf_accuracy), 0.0)
                w = (snr * snr) / (1.0 + (a * snr) ** 2)
                sw = float(np.sum(w))
                sw2 = float(np.sum(w * w))
                if sw > 0.0 and sw2 > 0.0:
                    n_eff = (sw * sw) / sw2
                    w_norm = w * (n_eff / sw)
                    return (psi * w_norm[:, None]).T @ psi, n_ok, float(n_eff)
        return psi.T @ psi, n_ok, float(n_ok)


def regularize_exposure_psfs(
    psf_paths,
    cat_paths,
    lambda_quad,
    lambda_lin=0.0,
    lambda_const=0.0,
    prior_mode="zero",
    fp_degree=1,
    fp_const_degree=6,
    fp_ridge=1e-3,
    static_template_path=None,
    star_thresh=20,
    chi2_thresh=10.0,
    gram_weight_mode="unweighted",
    psf_accuracy=0.01,
    output_summary_path=None,
):
    """Regularize all valid degree-2 PSFEx `.psf` files of one exposure in place.

    Writes each updated `.psf` atomically and records ``PSFREG_L``, ``PSFREG_1``,
    ``PSFREG_P``, and ``PSFREG_D`` (plus ``PSFREG_0`` when ``lambda_const > 0`` and
    ``PSFREG_W`` when ``gram_weight_mode != 'unweighted'``) in its HDU header.
    Refuses to double-regularize a file that already carries ``PSFREG_L``.
    """
    t0 = time.time()
    if lambda_quad <= 0.0 and lambda_lin <= 0.0 and lambda_const <= 0.0:
        summary = {
            "status": "noop",
            "lambda_quad": float(lambda_quad),
            "lambda_lin": float(lambda_lin),
            "lambda_const": float(lambda_const),
            "prior_mode": prior_mode,
            "n_regularized": 0,
        }
        if output_summary_path:
            Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    if prior_mode not in ("zero", "focal_plane", "fp_global", "static"):
        raise ValueError(f"Unsupported prior_mode={prior_mode!r}")

    exp_ids = {
        e
        for p in (*psf_paths, *cat_paths)
        if (e := _exp_ccd_from_path(p)[0]) is not None
    }
    if len(exp_ids) > 1:
        raise ValueError(
            f"regularize_exposure_psfs expects one exposure, got {sorted(exp_ids)}"
        )

    psf_by_ccd = {_ccd_id_from_path(p): p for p in psf_paths}
    cat_by_ccd = {_ccd_id_from_path(p): p for p in cat_paths}

    static_tmpl = {}
    if static_template_path:
        npz = np.load(static_template_path)
        for key in npz.files:
            if key.isdigit():
                static_tmpl[int(key)] = np.asarray(npz[key], dtype=np.float64)
    elif prior_mode == "static":
        raise ValueError("prior_mode='static' requires static_template_path")

    loaded = {}
    skipped = []
    for ccd, psf_path in sorted(psf_by_ccd.items()):
        cat_path = cat_by_ccd.get(ccd)
        if cat_path is None:
            skipped.append((ccd, "missing_cat"))
            continue
        with fits.open(psf_path) as hdul:
            hdr = hdul[1].header
            if "PSFREG_L" in hdr:
                raise RuntimeError(
                    f"{psf_path} is already regularized (PSFREG_L={hdr['PSFREG_L']})"
                )
            deg = int(hdr.get("POLDEG1") or 0)
            n_acc = int(hdr.get("ACCEPTED", 0))
            chi2 = float(hdr.get("CHI2", 999.0))
            if deg != 2 or n_acc < star_thresh or chi2 > chi2_thresh:
                skipped.append((ccd, f"deg={deg},acc={n_acc},chi2={chi2:.2f}"))
                continue
            B = np.array(hdul[1].data[0][0], dtype=np.float64)
            M = psfex_to_ortho_matrix(
                float(hdr["POLZERO1"]),
                float(hdr["POLSCAL1"]),
                float(hdr["POLZERO2"]),
                float(hdr["POLSCAL2"]),
            )
            L_loc = np.tensordot(M, B, axes=(1, 0))
            L_glob = local_to_global(L_loc, ccd)
        G_loc, n_cat, n_eff = _load_gram_from_psfex_cat(
            cat_path, gram_weight_mode=gram_weight_mode, psf_accuracy=psf_accuracy
        )
        if G_loc is None:
            skipped.append((ccd, f"cat_stars={n_cat}"))
            continue
        loaded[ccd] = {
            "psf_path": psf_path,
            "M_inv": np.linalg.inv(M),
            "L_glob": L_glob,
            "G_glob": gram_local_to_global(G_loc, ccd),
            "n_acc": n_acc,
            "n_eff": n_eff,
            "chi2": chi2,
        }

    if not loaded:
        summary = {
            "status": "no_valid_ccds",
            "lambda_quad": float(lambda_quad),
            "prior_mode": prior_mode,
            "n_regularized": 0,
            "skipped": skipped,
        }
        if output_summary_path:
            Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    if prior_mode == "focal_plane":
        priors = fit_focal_plane_quad_prior(
            {c: v["L_glob"] for c, v in loaded.items()},
            {c: v["G_glob"] for c, v in loaded.items()},
            fp_degree=fp_degree,
        )
    elif prior_mode == "fp_global":
        priors = fit_global_focal_plane_prior(
            {c: v["L_glob"] for c, v in loaded.items()},
            {c: v["n_acc"] for c, v in loaded.items()},
            ccd_chi2={c: v["chi2"] for c, v in loaded.items()},
            fp_degree=fp_degree,
            fp_const_degree=fp_const_degree,
            ridge=fp_ridge,
        )
        if static_tmpl:
            for c, pr in priors.items():
                if c not in static_tmpl:
                    continue
                delta = static_tmpl[c]
                if delta.shape == pr.shape:
                    priors[c] = pr + delta
                elif delta.shape == pr[3:6].shape:
                    pr = pr.copy()
                    pr[3:6] = pr[3:6] + delta
                    priors[c] = pr
                else:
                    raise ValueError(
                        f"Static template for CCD {c} has shape {delta.shape}, expected {pr.shape} or {pr[3:6].shape}"
                    )
    elif prior_mode == "static":
        priors = {
            c: static_tmpl.get(c, np.zeros_like(v["L_glob"][3:6]))
            for c, v in loaded.items()
        }
    else:
        priors = {
            c: np.concatenate(
                [
                    np.asarray(v["L_glob"][:1], dtype=np.float64),
                    np.zeros_like(v["L_glob"][1:], dtype=np.float64),
                ],
                axis=0,
            )
            for c, v in loaded.items()
        }

    q_ratios = []
    for ccd, item in loaded.items():
        L_raw = item["L_glob"]
        L_reg_glob = gram_ridge_regularize(
            L_raw,
            item["G_glob"],
            priors[ccd],
            lambda_quad=lambda_quad,
            lambda_lin=lambda_lin,
            lambda_const=lambda_const,
        )
        raw_norm2 = float(np.sum(L_raw[3:6] ** 2))
        reg_norm2 = float(np.sum(L_reg_glob[3:6] ** 2))
        if raw_norm2 > 0:
            q_ratios.append(reg_norm2 / raw_norm2)

        L_reg_loc = local_to_global(L_reg_glob, ccd)
        B_reg = np.tensordot(item["M_inv"], L_reg_loc, axes=(1, 0))

        psf_path = item["psf_path"]
        tmp_path = f"{psf_path}.regtmp.{os.getpid()}"
        with fits.open(psf_path) as hdul:
            orig_dtype = hdul[1].data["PSF_MASK"].dtype
            hdul[1].data["PSF_MASK"][0] = B_reg.astype(orig_dtype)
            hdr = hdul[1].header
            hdr["PSFREG_L"] = (
                -1.0 if math.isinf(lambda_quad) else float(lambda_quad),
                "Gram-Ridge quadratic penalty (-1=inf)",
            )
            hdr["PSFREG_1"] = (float(lambda_lin), "Gram-Ridge linear penalty")
            if lambda_const > 0.0:
                hdr["PSFREG_0"] = (float(lambda_const), "Gram-Ridge constant penalty")
            hdr["PSFREG_P"] = (prior_mode, "PSFEx regularization prior mode")
            hdr["PSFREG_D"] = (int(fp_degree), "Focal-plane prior polynomial degree")
            if gram_weight_mode != "unweighted":
                hdr["PSFREG_W"] = (gram_weight_mode, "Gram matrix star weight mode")
            hdul.writeto(tmp_path, overwrite=True)
        os.replace(tmp_path, psf_path)

    summary = {
        "status": "ok",
        "lambda_quad": -1.0 if math.isinf(lambda_quad) else float(lambda_quad),
        "lambda_lin": float(lambda_lin),
        "lambda_const": float(lambda_const),
        "prior_mode": prior_mode,
        "fp_degree": int(fp_degree),
        "fp_const_degree": int(fp_const_degree),
        "fp_ridge": float(fp_ridge),
        "gram_weight_mode": gram_weight_mode,
        "n_regularized": len(loaded),
        "n_skipped": len(skipped),
        "median_n_acc": float(np.median([v["n_acc"] for v in loaded.values()])),
        "median_n_eff": float(np.median([v["n_eff"] for v in loaded.values()])),
        "median_q_power_ratio": float(np.median(q_ratios)) if q_ratios else None,
        "seconds": round(time.time() - t0, 4),
    }
    if output_summary_path:
        Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
    return summary
