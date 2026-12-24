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

``prior_mode="joint"`` takes no penalties. It estimates the coefficients of all
of an exposure's CCDs together (``fit_exposure_jointly``): a focal-plane
polynomial plus a departure of each CCD from it, each CCD's raw fit weighted by
the noise its stars' S/N implies. The variances are ``JOINT_SCALES``.
``prior_mode="joint_stars"`` adds to it a correction that follows the stars
between them (:mod:`star_field`).
``prior_mode="stack5"``, ``"rung2_nonaffine"``, ``"jax_nonaffine"``, and
``"jax_nonaffine_chromatic"`` fit the standalone zero-PSFEx 40-CCD non-affine
JAX pixel PSF model (:mod:`shapepipe.modules.jax_psf_package`) directly from
the exposure star catalogues and emit standard PSFEx-compatible ``.psf`` files.
``prior_mode="jax_pixel"`` replaces ``star_field`` with the Rung 1 3-parameter
JAX pixel-Fisher layer on top of PSFEx.
"""

import json
import math
import os
import re
import time
from pathlib import Path

import numpy as np
from astropy.io import fits

JAX_NONAFFINE_MODES = (
    "stack5",
    "rung2_nonaffine",
    "jax_nonaffine",
    "jax_nonaffine_chromatic",
    "jax_nonaffine_shared_optics",
    "stack5_shared_optics",
)
JAX_RUNG1_MODES = ("jax_pixel",)
ALL_JAX_MODES = JAX_NONAFFINE_MODES + JAX_RUNG1_MODES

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
    ridge=1e-3,
    grid_n=5,
    min_fit_ccds=6,
    fit_max_chi2=2.5,
):
    """Fit a continuous degree-``fp_degree`` 2D focal-plane polynomial across all
    valid CCDs of an exposure using Frisch-Waugh-Lovell per-CCD piston centering,
    and project it back into each CCD's orthonormal Legendre basis ``L_prior[1:6]``.

    Centering both design and stamps within each CCD eliminates arbitrary per-CCD
    constant focus-height pistons exactly, producing coupled linear and quadratic
    intra-CCD priors from one smooth global focal-plane PSF surface.
    """
    ccds = sorted(ccd_L_glob.keys())
    ny, nx = next(iter(ccd_L_glob.values())).shape[1:]
    if len(ccds) < min_fit_ccds:
        return {c: np.zeros((6, ny, nx), dtype=np.float64) for c in ccds}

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

    priors = {}
    for c in ccds:
        fp_grid = np.tensordot(ccd_X[c], C_fp, axes=(1, 0))
        priors[c] = (pinv_psi @ fp_grid.reshape(len(ug_f), -1)).reshape(6, ny, nx)
    return priors


# Maximum-likelihood scales of star moments over MegaCam exposures, for the part
# of a stamp with the angular symmetry of an ellipticity (in ellipticity) and for
# the rest (in relative size): rms departure of a CCD's constant, linear and
# quadratic modes from a smooth focal plane, and a star's error (floor, a) with
# variance floor^2 + (a / SNR)^2.
JOINT_SCALES = {
    "shape": {"ccd": (0.0027, 0.0015, 0.00088), "star": (0.0030, 0.98)},
    "size": {"ccd": (0.023, 0.0080, 0.0047), "star": (0.015, 2.35)},
}
JOINT_FP_DEGREE = 8
JOINT_FP_RMS = 0.1  # prior rms of each focal-plane polynomial coefficient


def focal_plane_poly(x, y):
    """Monomials of degree up to ``JOINT_FP_DEGREE`` at focal-plane pixels."""
    x, y = (x - XC) / 1e4, (y + 200.0) / 1e4
    return np.column_stack(
        [x**i * y ** (d - i) for d in range(JOINT_FP_DEGREE + 1) for i in range(d + 1)]
    )


def joint_prior_covariance(ccds, ccd_rms):
    """Prior covariance ``(6n, 6n)`` of the Legendre modes of ``ccds``: a
    focal-plane polynomial, projected on each CCD's modes, plus independent
    departures of each CCD with rms ``ccd_rms`` (constant, linear, quadratic).
    """
    nodes, weights = np.polynomial.legendre.leggauss(4)
    u, v = (a.ravel() for a in np.meshgrid(nodes, nodes))
    project = ortho_design(u, v) * (np.outer(weights, weights).ravel() / 4)[:, None]
    modes = []
    for ccd in ccds:
        cx, cy = ccd_center_fp(ccd)
        modes.append(project.T @ focal_plane_poly(cx + LX * u, cy + LY * v))
    modes = np.concatenate(modes) * JOINT_FP_RMS
    const, lin, quad = ccd_rms
    rms = np.tile([const, lin, lin, quad, quad, quad], len(ccds))
    return modes @ modes.T + np.diag(rms**2)


def ellipticity_part(stamps):
    """Part of ``(..., n, n)`` stamps that changes sign under a 90 degree turn."""
    quarter = [np.rot90(stamps, k, axes=(-2, -1)) for k in range(4)]
    return (quarter[0] - quarter[1] + quarter[2] - quarter[3]) / 4


def fit_exposure_jointly(ccd_L_glob, ccd_stars):
    """Best linear estimate of every CCD's Legendre coefficients from the raw
    fits of all of them.

    ``ccd_stars`` maps each CCD to the design ``(n_star, 6)`` and S/N of its
    accepted stars, in the focal-plane frame. A raw fit is the truth plus noise
    of inverse covariance ``W = sum_s w_s psi_s psi_s^T``, ``w_s`` the inverse
    variance of a star; the truth has covariance ``P``
    (``joint_prior_covariance``) about the exposure's mean stamp. The estimate
    ``P (1 + W P)^-1 W raw`` needs no inverse of ``W``: a CCD whose stars leave a
    mode unconstrained takes that mode from the other CCDs.
    """
    ccds = sorted(ccd_L_glob)
    raw = np.array([ccd_L_glob[c] for c in ccds])
    mean = np.zeros_like(raw)
    mean[:, 0] = np.average(
        raw[:, 0], axis=0, weights=[len(ccd_stars[c][1]) for c in ccds]
    )
    delta = raw - mean
    shape = ellipticity_part(delta)
    out = mean
    for part, scales in (
        (shape, JOINT_SCALES["shape"]),
        (delta - shape, JOINT_SCALES["size"]),
    ):
        prior = joint_prior_covariance(ccds, scales["ccd"])
        info = np.zeros_like(prior)
        floor, a = scales["star"]
        for i, c in enumerate(ccds):
            psi, snr = ccd_stars[c]
            weight = 1.0 / (floor**2 + (a / snr) ** 2)
            block = slice(6 * i, 6 * i + 6)
            info[block, block] = (psi * weight[:, None]).T @ psi
        flat = part.reshape(6 * len(ccds), -1)
        solved = np.linalg.solve(np.eye(len(prior)) + info @ prior, info @ flat)
        out = out + (prior @ solved).reshape(raw.shape)
    return dict(zip(ccds, out))


def gram_ridge_regularize(L_glob, G_glob, prior, lambda_quad, lambda_lin=0.0):
    """Apply exact Gram-matrix Ridge regularization to linear and quadratic subspaces.

    Solves ``(G + Lambda) L_reg = G L_glob + Lambda L_prior`` with
    ``Lambda = diag(0, lambda_lin, lambda_lin, lambda_quad, lambda_quad, lambda_quad)``.
    ``prior`` may have shape ``(3, ny, nx)`` (quadratic modes only) or ``(6, ny, nx)``
    (full Legendre modes; piston ``[0]`` is always unpenalized). For
    ``math.isinf(lambda_quad)`` or ``lambda_quad >= 1e9`` with ``lambda_lin == 0``,
    pins the quadratic modes exactly to the quadratic prior and re-optimizes the
    constant and linear modes on ``G_glob``.
    """
    ny, nx = L_glob.shape[1:]
    L_flat = L_glob.reshape(6, -1)
    if prior.shape[0] == 3:
        Q_flat = prior.reshape(3, -1)
        P_flat = np.vstack([L_flat[:3], Q_flat])
    elif prior.shape[0] == 6:
        P_flat = prior.reshape(6, -1).copy()
        P_flat[0] = L_flat[0]
        Q_flat = P_flat[3:6]
    else:
        raise ValueError(f"Expected prior leading dim 3 or 6, got {prior.shape}")

    if (math.isinf(lambda_quad) or lambda_quad >= 1e9) and lambda_lin <= 0.0:
        # Exact constrained limit: L_reg[3:6] = Q_prior,
        # G_LL L_reg[:3] + G_LQ Q_prior = G_LL L_raw[:3] + G_LQ L_raw[3:6]
        G_ll = G_glob[:3, :3]
        G_lq = G_glob[:3, 3:6]
        dQ = L_flat[3:6] - Q_flat
        L_lin = L_flat[:3] + np.linalg.lstsq(G_ll, G_lq @ dQ, rcond=None)[0]
        return np.vstack([L_lin, Q_flat]).reshape(6, ny, nx)

    Lam = np.diag(
        [
            0.0,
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


def _add_static_ccd_map(psf_paths, map_path):
    """Add the static per-CCD map at ``map_path`` to each ``.psf``'s STAR_FIELD."""
    from shapepipe.modules.psfex_reg_package import star_field

    ccd_map = star_field.static_ccd_map(map_path)
    for psf_path in psf_paths:
        star_field.add_static_ccd_map(
            psf_path, _ccd_id_from_path(psf_path), ccd_map,
            os.path.basename(map_path),
        )


def _load_stars_from_psfex_cat(cat_path, ccd):
    """Design ``(n, 6)`` in the focal-plane frame, S/N and pixel positions of the
    accepted stars."""
    with fits.open(cat_path) as hdul:
        data = hdul["LDAC_OBJECTS"].data
        data = data[data["FLAGS_PSF"] == 0]
        vc = np.asarray(data["VECTOR_CONTEXT"], dtype=np.float64)
        sign = -1.0 if is_top_ccd(ccd) else 1.0
        u, v = ccd_coordinates(vc)
        psi = ortho_design(sign * u, sign * v)
        return psi, np.asarray(data["SNR_PSF"], dtype=np.float64), vc[:, :2]


def _normalize_star_split_half(star_split_half):
    """Normalize star_split_half to '', 'A', or 'B' ('full' maps to '')."""
    val = str(star_split_half or "").strip().upper()
    if val in ("", "FULL"):
        return ""
    if val in ("A", "B"):
        return val
    raise ValueError(
        f"Unsupported star_split_half={star_split_half!r}; expected '', 'full', 'A', or 'B'"
    )


def regularize_exposure_psfs(
    psf_paths=(),
    cat_paths=(),
    lambda_quad=0.0,
    lambda_lin=0.0,
    prior_mode="zero",
    fp_degree=1,
    static_template_path=None,
    star_thresh=20,
    chi2_thresh=10.0,
    output_summary_path=None,
    star_paths=None,
    star_split_half="",
    out_psf_dir=None,
    output_psf_dir=None,
    bpz_dir="",
    gaia_cat="",
    own_star_cat="",
    star_colours=None,
    star_field_eps=1.0,
    static_ccd_map_path="",
    backend="auto",
):
    """Regularize (or fit standalone JAX) `.psf` files of one exposure.

    Writes each updated `.psf` atomically and records ``PSFREG_L``, ``PSFREG_1``,
    ``PSFREG_P``, and ``PSFREG_D`` in its HDU header. Refuses to double-regularize
    a file that already carries ``PSFREG_L``. ``star_paths``, the pair of lists of
    training and reserve star catalogues, is needed by ``joint_stars`` and all
    ``jax_*`` / ``stack5`` / ``rung2_nonaffine`` modes. ``static_ccd_map_path``,
    for the modes that write a ``STAR_FIELD``, adds that static per-CCD map to it
    (:func:`~shapepipe.modules.psfex_reg_package.star_field.add_static_ccd_map`).
    """
    t0 = time.time()
    norm_split = _normalize_star_split_half(star_split_half)
    is_jax_nonaffine = prior_mode in JAX_NONAFFINE_MODES
    is_jax_rung1 = prior_mode in JAX_RUNG1_MODES
    joint = prior_mode in ("joint", "joint_stars") or is_jax_rung1
    if (
        prior_mode not in ("zero", "focal_plane", "fp_global", "static")
        and not joint
        and not is_jax_nonaffine
    ):
        raise ValueError(f"Unsupported prior_mode={prior_mode!r}")
    if static_ccd_map_path and not (
        prior_mode == "joint_stars" or is_jax_rung1 or is_jax_nonaffine
    ):
        raise ValueError(
            f"prior_mode={prior_mode!r} writes no STAR_FIELD for a static CCD map"
        )

    if not joint and not is_jax_nonaffine and lambda_quad <= 0.0 and lambda_lin <= 0.0:
        summary = {
            "status": "noop",
            "lambda_quad": float(lambda_quad),
            "lambda_lin": float(lambda_lin),
            "prior_mode": prior_mode,
            "n_regularized": 0,
        }
        if output_summary_path:
            Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    all_id_paths = list(psf_paths) + list(cat_paths)
    if star_paths:
        for group in star_paths:
            all_id_paths.extend(group)
    exp_ids = {
        e
        for p in all_id_paths
        if (e := _exp_ccd_from_path(p)[0]) is not None
    }
    if len(exp_ids) > 1:
        raise ValueError(
            f"regularize_exposure_psfs expects one exposure, got {sorted(exp_ids)}"
        )

    if is_jax_nonaffine:
        if not star_paths or not star_paths[0]:
            raise ValueError(
                f"prior_mode={prior_mode!r} requires training star catalogues in star_paths"
            )
        train_paths = list(star_paths[0])
        reserve_paths = list(star_paths[1]) if len(star_paths) > 1 else []
        psf_by_ccd = {_ccd_id_from_path(p): p for p in psf_paths}
        resolved_out_dir = output_psf_dir or out_psf_dir
        if psf_by_ccd:
            for psf_path in psf_by_ccd.values():
                with fits.open(psf_path) as hdul:
                    if "PSFREG_L" in hdul[1].header:
                        raise RuntimeError(
                            f"{psf_path} is already regularized "
                            f"(PSFREG_L={hdul[1].header['PSFREG_L']})"
                        )
            if not resolved_out_dir:
                resolved_out_dir = os.path.dirname(psf_paths[0])
        elif not resolved_out_dir:
            if output_summary_path:
                resolved_out_dir = str(
                    Path(output_summary_path).resolve().parents[2]
                    / "psfex_runner"
                    / "output"
                )
            else:
                raise ValueError(
                    f"prior_mode={prior_mode!r} requires existing psf_paths, output_psf_dir, or output_summary_path"
                )

        norm_backend = str(backend or "auto").strip().lower()
        if norm_backend not in ("auto", "gpu", "cpu"):
            raise ValueError(
                f"Unsupported PSF backend={backend!r}; expected 'auto', 'gpu', or 'cpu'"
            )
        server_env = (
            os.environ.get("SP_JAX_PSF_SERVER", "").strip()
            or os.environ.get("SP_JAX_SERVER", "").strip()
        )
        if norm_backend != "cpu" and server_env and star_colours is None and not psf_by_ccd:
            from shapepipe.modules.jax_psf_package import (
                gpu_server as jax_psf_srv,
            )

            sock = jax_psf_srv._choose_socket(server_env)
            summary = jax_psf_srv.submit_to_server(
                sock,
                {
                    "op": "psf",
                    "train_paths": train_paths,
                    "reserve_paths": reserve_paths,
                    "out_psf_dir": str(resolved_out_dir),
                    "prior_mode": prior_mode,
                    "bpz_dir": str(bpz_dir or ""),
                    "gaia_cat": str(gaia_cat or ""),
                    "own_star_cat": str(own_star_cat or ""),
                    "star_split_half": norm_split,
                    "optics_prior_path": static_template_path,
                    "backend": norm_backend,
                },
            )
        else:
            from shapepipe.modules.jax_psf_package import pipeline as jax_pipe

            summary = jax_pipe.run_standalone_rung2_exposure(
                train_paths=train_paths,
                reserve_paths=reserve_paths,
                out_psf_dir=str(resolved_out_dir),
                prior_mode=prior_mode,
                bpz_dir=str(bpz_dir or ""),
                gaia_cat=str(gaia_cat or ""),
                own_star_cat=str(own_star_cat or ""),
                star_split_half=norm_split,
                star_colours=star_colours,
                out_psf_paths_by_ccd=psf_by_ccd or None,
                backend=norm_backend,
                optics_prior_path=static_template_path,
            )
        if static_ccd_map_path and summary.get("n_regularized", 0) > 0:
            written = psf_by_ccd or {
                _ccd_id_from_path(p): os.path.join(
                    resolved_out_dir, f"{Path(p).stem}.psf"
                )
                for p in train_paths
            }
            _add_static_ccd_map(
                [p for p in written.values() if os.path.exists(p)],
                static_ccd_map_path,
            )
            summary["static_ccd_map"] = os.path.basename(static_ccd_map_path)
        if output_summary_path:
            Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
        return summary

    if joint:
        lambda_quad, lambda_lin, fp_degree = 0.0, 0.0, JOINT_FP_DEGREE

    psf_by_ccd = {_ccd_id_from_path(p): p for p in psf_paths}
    cat_by_ccd = {_ccd_id_from_path(p): p for p in cat_paths}

    static_Q = {}
    if prior_mode == "static":
        if not static_template_path:
            raise ValueError("prior_mode='static' requires static_template_path")
        npz = np.load(static_template_path)
        for key in npz.files:
            static_Q[int(key)] = np.asarray(npz[key], dtype=np.float64)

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
            sampling = float(hdr.get("PSF_SAMP", 1.0))
            B = np.array(hdul[1].data[0][0], dtype=np.float64)
            M = psfex_to_ortho_matrix(
                float(hdr["POLZERO1"]),
                float(hdr["POLSCAL1"]),
                float(hdr["POLZERO2"]),
                float(hdr["POLSCAL2"]),
            )
            L_loc = np.tensordot(M, B, axes=(1, 0))
            L_glob = local_to_global(L_loc, ccd)
        psi, snr, accepted = _load_stars_from_psfex_cat(cat_path, ccd)
        if len(snr) < 6:
            skipped.append((ccd, f"cat_stars={len(snr)}"))
            continue
        loaded[ccd] = {
            "psf_path": psf_path,
            "M_inv": np.linalg.inv(M),
            "L_glob": L_glob,
            "G_glob": psi.T @ psi,
            "stars": (psi, snr),
            "accepted": accepted,
            "sampling": sampling,
            "n_acc": n_acc,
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

    if joint:
        priors = fit_exposure_jointly(
            {c: v["L_glob"] for c, v in loaded.items()},
            {c: v["stars"] for c, v in loaded.items()},
        )
    elif prior_mode == "focal_plane":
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
        )
    elif prior_mode == "static":
        priors = {
            c: static_Q.get(c, np.zeros_like(v["L_glob"][3:6]))
            for c, v in loaded.items()
        }
    else:
        priors = {c: np.zeros_like(v["L_glob"]) for c, v in loaded.items()}

    star_grids = {}
    star_fits = {}
    jax_grids = {}
    if prior_mode == "joint_stars":
        from shapepipe.modules.psfex_reg_package import star_field

        if not star_paths or not star_paths[0]:
            raise ValueError(
                "prior_mode='joint_stars' requires star_paths with training catalogues"
            )
        train = {_ccd_id_from_path(p): p for p in star_paths[0]}
        reserve = (
            {_ccd_id_from_path(p): p for p in star_paths[1]}
            if len(star_paths) > 1 and star_paths[1]
            else {}
        )
        star_grids, star_fits = star_field.star_fields(
            {
                c: {
                    "modes": local_to_global(priors[c], c),
                    "sampling": v["sampling"],
                    "accepted": v["accepted"],
                    "train": train[c],
                    "reserve": reserve.get(c),
                }
                for c, v in loaded.items()
                if c in train
            },
            train_only=bool(norm_split),
            eps=star_field_eps,
            return_fit=True,
        )
    elif is_jax_rung1:
        from shapepipe.modules.jax_psf_package import pipeline as jax_pipe

        if not star_paths or not star_paths[0]:
            raise ValueError(f"prior_mode={prior_mode!r} requires star_paths with training catalogues")
        train = {_ccd_id_from_path(p): p for p in star_paths[0]}
        reserve = (
            {_ccd_id_from_path(p): p for p in star_paths[1]}
            if len(star_paths) > 1 and star_paths[1]
            else {}
        )
        jax_grids = jax_pipe.jax_pixel_star_fields(
            {
                c: {
                    "modes": local_to_global(priors[c], c),
                    "sampling": v["sampling"],
                    "accepted": v["accepted"],
                    "train": train[c],
                    "reserve": reserve.get(c),
                }
                for c, v in loaded.items()
                if c in train
            },
            star_colours=star_colours,
            chromatic_mode="none",
            train_only=bool(norm_split),
            star_split_half=norm_split,
        )

    q_ratios = []
    for ccd, item in loaded.items():
        L_raw = item["L_glob"]
        if joint:
            L_reg_glob = priors[ccd]
        else:
            L_reg_glob = gram_ridge_regularize(
                L_raw,
                item["G_glob"],
                priors[ccd],
                lambda_quad=lambda_quad,
                lambda_lin=lambda_lin,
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
            hdr["PSFREG_P"] = (prior_mode, "PSFEx regularization prior mode")
            hdr["PSFREG_D"] = (int(fp_degree), "Focal-plane prior polynomial degree")
            if norm_split:
                hdr["PSFSPLIT"] = (
                    norm_split,
                    "Disjoint 50/50 star-split half (A or B)",
                )
                hdr["SFTRNONY"] = (
                    True,
                    "STAR_FIELD trained on training half only",
                )
            if ccd in star_grids:
                star_field.write_star_field(
                    hdul,
                    star_grids[ccd],
                    L_reg_loc[0],
                    star_fit=star_fits.get(ccd),
                    ccd=ccd,
                )
            elif ccd in jax_grids:
                from shapepipe.modules.jax_psf_package import (
                    pipeline as jax_pipe,
                )

                jax_pipe.write_jax_star_field(hdul, jax_grids[ccd])
            hdul.writeto(tmp_path, overwrite=True)
        os.replace(tmp_path, psf_path)
    if static_ccd_map_path:
        _add_static_ccd_map(
            [item["psf_path"] for ccd, item in loaded.items()
             if ccd in star_grids or ccd in jax_grids],
            static_ccd_map_path,
        )

    summary = {
        "status": "ok",
        "lambda_quad": -1.0 if math.isinf(lambda_quad) else float(lambda_quad),
        "lambda_lin": float(lambda_lin),
        "prior_mode": prior_mode,
        "fp_degree": int(fp_degree),
        "star_split_half": norm_split or "full",
        "n_regularized": len(loaded),
        "n_skipped": len(skipped),
        "median_n_acc": float(np.median([v["n_acc"] for v in loaded.values()])),
        "median_q_power_ratio": float(np.median(q_ratios)) if q_ratios else None,
        "seconds": round(time.time() - t0, 4),
    }
    if static_ccd_map_path:
        summary["static_ccd_map"] = os.path.basename(static_ccd_map_path)
    if output_summary_path:
        Path(output_summary_path).write_text(json.dumps(summary, indent=2) + "\n")
    return summary
