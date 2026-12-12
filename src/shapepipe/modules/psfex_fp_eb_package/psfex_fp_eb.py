"""Focal-plane Empirical-Bayes regularization for per-CCD PSFEx models.

Fits a sky-oriented global focal-plane polynomial across all valid CCDs of an
exposure, projects it back into each CCD's pixel frame, and shrinks each CCD's
linear and quadratic Legendre PSF atoms toward the focal-plane prior with
sample-size weights ``w = N / (N + N_0)`` while preserving per-CCD constant
piston (focus-height step). The regularized cubes are written back in PSFEx's
native monomial format so ``psfex_interp`` and ``ngmix`` consume them directly.
"""

import math
import os
import re
import tempfile
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS

_CCD_SUFFIX_RE = re.compile(r"-(\d+)-(\d+)\.(?:psf|fits)$")


def _extract_exp_ccd(path):
    """Extract ``(exp_id, ccd)`` integers from a trailing ``-<exp>-<ccd>.(psf|fits)`` stem."""
    m = _CCD_SUFFIX_RE.search(os.path.basename(str(path)))
    if m is None:
        raise ValueError(f"Cannot parse exposure/CCD index from filename: {path}")
    return int(m.group(1)), int(m.group(2))


def monomial_design(xs, ys, deg):
    """PSFEx monomial design matrix matching ``psfex_interp`` ordering.

    Ordering for degree 2: ``[1, xs, xs^2, ys, xs*ys, ys^2]``.
    """
    cols = [xs**i for i in range(deg + 1)]
    for i in range(1, deg + 1):
        for j in range(deg - i + 1):
            cols.append((xs**j) * (ys**i))
    return np.column_stack(cols)


def legendre_design(u, v):
    """Orthogonalized degree-2 Legendre basis on ``[-1, 1]^2``."""
    return np.column_stack(
        [
            np.ones_like(u),
            u,
            v,
            1.5 * u**2 - 0.5,
            u * v,
            1.5 * v**2 - 0.5,
        ]
    )


def focal_plane_design(ux, vy, deg):
    """Full 2D polynomial basis of degree ``deg`` in focal-plane coords."""
    return np.column_stack(
        [ux**i * vy ** (d - i) for d in range(deg + 1) for i in range(d + 1)]
    )


def eval_psfex_grid(hdr, basis, x, y):
    """Evaluate a PSFEx monomial cube ``(K, ny, nx)`` at pixel arrays ``(x, y)``."""
    deg = int(hdr.get("POLDEG1") or 0)
    if deg == 0:
        base = basis if basis.ndim == 2 else basis[0]
        return np.repeat(base[None, :, :], len(x), axis=0)
    xs = (x - float(hdr["POLZERO1"])) / float(hdr["POLSCAL1"])
    ys = (y - float(hdr["POLZERO2"])) / float(hdr["POLSCAL2"])
    M = monomial_design(xs, ys, deg)
    return np.tensordot(M, basis, axes=(1, 0))


def _fit_monomial_from_grid(hdr, grid_stamps, x, y):
    """Convert evaluated stamps on a grid back to exact PSFEx monomial atoms."""
    deg = int(hdr.get("POLDEG1") or 0)
    xs = (x - float(hdr["POLZERO1"])) / float(hdr["POLSCAL1"])
    ys = (y - float(hdr["POLZERO2"])) / float(hdr["POLSCAL2"])
    M = monomial_design(xs, ys, deg)
    ny, nx = grid_stamps.shape[1], grid_stamps.shape[2]
    atoms = np.linalg.lstsq(M, grid_stamps.reshape(len(x), -1), rcond=None)[0]
    return atoms.reshape(M.shape[1], ny, nx)


def _ccd_sky_orientation(header):
    """Return ``(astropy_wcs, naxis1, naxis2, flip_180)`` from a CCD header."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        aw = WCS(header)
    nx = int(header.get("NAXIS1", 2048))
    ny = int(header.get("NAXIS2", 4612))
    # MegaCam northern CCDs are rotated 180 deg relative to southern CCDs
    # (CD2_2 < 0 when +y points South). Rotating pixel stamps by 180 deg puts
    # all 40 CCDs in one continuous sky-oriented focal-plane frame.
    cd22 = float(header.get("CD2_2", header.get("CDELT2", 1.0)))
    return aw, nx, ny, (cd22 < 0.0)


def regularize_exposure_psfex(
    psf_paths,
    image_paths,
    fp_degree=6,
    n_lin=40.0,
    n_quad=200.0,
    min_stars=22,
    max_chi2=2.0,
    ridge=1e-3,
    grid_n=5,
    min_fit_ccds=6,
    output_dir=None,
):
    """Regularize all degree-2 PSFEx cubes of one exposure toward a focal-plane model.

    Parameters
    ----------
    psf_paths : sequence of str or Path
        Paths to per-CCD ``.psf`` FITS files for a single exposure.
    image_paths : sequence of str or Path
        Paths to per-CCD split exposure FITS files carrying the WCS headers.
    fp_degree : int
        Polynomial degree of the global focal-plane PSF model (default 4).
    n_lin : float
        Empirical-Bayes prior strength for linear CCD atoms
        (``w_1 = ACCEPTED / (ACCEPTED + n_lin)``; ``0.0`` keeps full CCD linear).
    n_quad : float
        Empirical-Bayes prior strength for quadratic CCD atoms
        (``w_2 = ACCEPTED / (ACCEPTED + n_quad)``).
    min_stars : int
        Minimum ``ACCEPTED`` stars for a CCD to enter the global focal-plane fit.
    max_chi2 : float
        Maximum ``CHI2`` for a CCD to enter the global focal-plane fit.
    ridge : float
        Small diagonal ridge on the focal-plane normal equations.
    grid_n : int
        Interior sampling points per axis per CCD (``grid_n >= 3``).
    min_fit_ccds : int
        Minimum valid CCDs required to perform focal-plane regularization;
        if fewer are valid, files are left untouched.
    output_dir : str or Path, optional
        If provided, write updated ``.psf`` files into ``output_dir``; otherwise
        update ``psf_paths`` atomically in place.

    Returns
    -------
    dict
        Summary statistics (``n_total``, ``n_fit_ccds``, ``n_updated``,
        ``median_w1``, ``median_w2``).
    """
    psf_by_ccd = {}
    exp_ids = set()
    for p in psf_paths:
        exp_id, ccd = _extract_exp_ccd(p)
        exp_ids.add(exp_id)
        psf_by_ccd[ccd] = Path(p)
    if len(exp_ids) > 1:
        raise ValueError(f"Expected single exposure in psf_paths, found {sorted(exp_ids)}")
    target_exp = next(iter(exp_ids)) if exp_ids else None
    img_by_ccd = {}
    for p in image_paths:
        exp_id, ccd = _extract_exp_ccd(p)
        if target_exp is None or exp_id == target_exp:
            img_by_ccd[ccd] = Path(p)

    models = {}
    wcs_info = {}
    centers_ra, centers_dec = [], []

    for ccd, ppath in sorted(psf_by_ccd.items()):
        if ccd not in img_by_ccd:
            continue
        with fits.open(ppath) as hdul:
            hdr = hdul[1].header.copy()
            if int(hdr.get("POLDEG1") or 0) != 2:
                continue
            if "FPEB_DEG" in hdr:
                continue
            basis = np.array(hdul[1].data["PSF_MASK"][0], dtype=np.float64)
        with fits.open(img_by_ccd[ccd], memmap=True) as hdul:
            ihdr = hdul[0].header if hdul[0].data is not None else hdul[1].header
            if "CTYPE1" not in ihdr and len(hdul) > 1:
                ihdr = hdul[1].header
            aw, nx, ny, flip = _ccd_sky_orientation(ihdr)
        r0, d0 = aw.all_pix2world(0.5 * nx, 0.5 * ny, 1)
        centers_ra.append(float(r0))
        centers_dec.append(float(d0))
        models[ccd] = (ppath, hdr, basis)
        wcs_info[ccd] = (aw, nx, ny, flip)

    if len(models) < min_fit_ccds:
        return {
            "n_total": len(psf_by_ccd),
            "n_fit_ccds": 0,
            "n_updated": 0,
            "median_w1": 1.0,
            "median_w2": 1.0,
        }

    ra_rad = np.radians(centers_ra)
    ra0 = math.degrees(math.atan2(float(np.mean(np.sin(ra_rad))), float(np.mean(np.cos(ra_rad))))) % 360.0
    dec0 = float(np.median(centers_dec))
    cosd = math.cos(math.radians(dec0))

    # Build per-CCD piston-centered focal-plane training matrix (Frisch-Waugh-Lovell):
    # centering X_fp and Y within each CCD eliminates arbitrary per-CCD constant
    # focus-height pistons exactly from the global focal-plane fit.
    fp_X_list, fp_Y_list, fp_wts = [], [], []
    n_fit_ccds = 0
    stamp_shape = None

    for ccd, (_, hdr, basis) in models.items():
        acc = float(hdr.get("ACCEPTED", 0))
        chi2 = float(hdr.get("CHI2", 999.0))
        if acc < min_stars or chi2 > max_chi2:
            continue
        aw, nx, ny, flip = wcs_info[ccd]
        gx, gy = np.meshgrid(
            np.linspace(0.08 * nx, 0.92 * nx, grid_n),
            np.linspace(0.08 * ny, 0.92 * ny, grid_n),
        )
        gx_f, gy_f = gx.ravel(), gy.ravel()
        rs, ds = aw.all_pix2world(gx_f, gy_f, 1)
        ux = ((rs - ra0 + 180.0) % 360.0 - 180.0) * cosd * 60.0 / 30.0
        vy = (ds - dec0) * 60.0 / 30.0
        st = eval_psfex_grid(hdr, basis, gx_f, gy_f)
        if flip:
            st = st[:, ::-1, ::-1]
        if stamp_shape is None:
            stamp_shape = st.shape[1:]
        elif st.shape[1:] != stamp_shape:
            continue
        Xc = focal_plane_design(ux, vy, fp_degree)[:, 1:]
        Yc = st.reshape(len(gx_f), -1)
        fp_X_list.append(Xc - Xc.mean(axis=0, keepdims=True))
        fp_Y_list.append(Yc - Yc.mean(axis=0, keepdims=True))
        fp_wts.append(np.full(len(gx_f), acc, dtype=np.float64))
        n_fit_ccds += 1

    if n_fit_ccds < min_fit_ccds:
        return {
            "n_total": len(psf_by_ccd),
            "n_fit_ccds": n_fit_ccds,
            "n_updated": 0,
            "median_w1": 1.0,
            "median_w2": 1.0,
        }

    X_fp = np.concatenate(fp_X_list, axis=0)
    fp_Y = np.concatenate(fp_Y_list, axis=0)
    fp_w = np.concatenate(fp_wts)
    fp_w /= np.mean(fp_w)

    Xw = X_fp * fp_w[:, None]
    n_terms = X_fp.shape[1]
    C_fp = np.linalg.solve(X_fp.T @ Xw + ridge * np.eye(n_terms), Xw.T @ fp_Y).reshape(
        n_terms, stamp_shape[0], stamp_shape[1]
    )

    # Regularize every degree-2 CCD and write standard PSFEx .psf files
    w1_list, w2_list = [], []
    n_updated = 0
    for ccd, (ppath, hdr, basis) in models.items():
        if basis.shape[1:] != stamp_shape:
            continue
        aw, nx, ny, flip = wcs_info[ccd]
        gx, gy = np.meshgrid(
            np.linspace(0.08 * nx, 0.92 * nx, grid_n),
            np.linspace(0.08 * ny, 0.92 * ny, grid_n),
        )
        gx_f, gy_f = gx.ravel(), gy.ravel()
        rs, ds = aw.all_pix2world(gx_f, gy_f, 1)
        ux = ((rs - ra0 + 180.0) % 360.0 - 180.0) * cosd * 60.0 / 30.0
        vy = (ds - dec0) * 60.0 / 30.0

        fp_grid = np.tensordot(
            focal_plane_design(ux, vy, fp_degree)[:, 1:], C_fp, axes=(1, 0)
        )
        if flip:
            fp_grid = fp_grid[:, ::-1, ::-1]
        ccd_grid = eval_psfex_grid(hdr, basis, gx_f, gy_f)

        u_g = (gx_f - 0.5 * nx) / (0.5 * nx)
        v_g = (gy_f - 0.5 * ny) / (0.5 * ny)
        L_mat = legendre_design(u_g, v_g)
        pinv_L = np.linalg.pinv(L_mat)

        B_ccd = (pinv_L @ ccd_grid.reshape(len(gx_f), -1)).reshape(
            6, stamp_shape[0], stamp_shape[1]
        )
        B_fp = (pinv_L @ fp_grid.reshape(len(gx_f), -1)).reshape(
            6, stamp_shape[0], stamp_shape[1]
        )

        acc = max(float(hdr.get("ACCEPTED", 0.0)), 0.0)
        w1 = 1.0 if n_lin <= 0.0 else acc / (acc + n_lin)
        w2 = 1.0 if n_quad <= 0.0 else acc / (acc + n_quad)

        B_reg = B_ccd.copy()
        B_reg[1:3] = w1 * B_ccd[1:3] + (1.0 - w1) * B_fp[1:3]
        B_reg[3:6] = w2 * B_ccd[3:6] + (1.0 - w2) * B_fp[3:6]

        reg_grid = np.tensordot(L_mat, B_reg, axes=(1, 0))
        new_basis = _fit_monomial_from_grid(hdr, reg_grid, gx_f, gy_f)

        dest = Path(output_dir) / ppath.name if output_dir is not None else ppath
        dest.parent.mkdir(parents=True, exist_ok=True)
        with fits.open(ppath) as hdul:
            hdu0 = hdul[0].copy()
            hdu1 = hdul[1].copy()
            dtype = hdu1.data["PSF_MASK"].dtype
            hdu1.data["PSF_MASK"][0] = new_basis.astype(dtype)
            hdu1.header["FPEB_DEG"] = (int(fp_degree), "Focal-plane EB polynomial degree")
            hdu1.header["FPEB_NL"] = (float(n_lin), "EB linear prior strength N_lin")
            hdu1.header["FPEB_NQ"] = (float(n_quad), "EB quadratic prior strength N_quad")
            hdu1.header["FPEB_W1"] = (round(w1, 6), "EB linear shrinkage weight")
            hdu1.header["FPEB_W2"] = (round(w2, 6), "EB quadratic shrinkage weight")
            hdu1.header["FPEB_NCC"] = (int(n_fit_ccds), "CCDs used in focal-plane fit")
            src_mode = os.stat(ppath).st_mode & 0o777
            fd, tmp_name = tempfile.mkstemp(dir=str(dest.parent), suffix=".psf.tmp")
            os.close(fd)
            try:
                fits.HDUList([hdu0, hdu1]).writeto(tmp_name, overwrite=True)
                os.chmod(tmp_name, src_mode)
                os.replace(tmp_name, str(dest))
            except Exception:
                if os.path.exists(tmp_name):
                    os.unlink(tmp_name)
                raise

        w1_list.append(w1)
        w2_list.append(w2)
        n_updated += 1

    return {
        "n_total": len(psf_by_ccd),
        "n_fit_ccds": n_fit_ccds,
        "n_updated": n_updated,
        "median_w1": float(np.median(w1_list)) if w1_list else 1.0,
        "median_w2": float(np.median(w2_list)) if w2_list else 1.0,
    }
