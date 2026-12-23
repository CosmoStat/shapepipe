"""PURE NUMPY/SCIPY CPU FALLBACK BACKEND FOR TRACTOR PHOTOMETRY.

Implements the exact same Fourier-Hankel Sersic forward model, analytic
k-space derivatives, Levenberg-Marquardt variable projection, Schur-complement
shape covariance, fixed-shape sky significance, and pixel-PSF GAaP estimator
as :mod:`.jax_backend`, using only NumPy so ShapePipe runs cleanly on CPU-only
containers without JAX installed.

"""

from __future__ import annotations

import numpy as np

from .constants import (
    DX_MAX_PIX,
    G_MAX,
    N_MAX,
    N_MIN,
    NPAR,
    PRIOR_SIG,
    RE_MAX_PIX,
    RE_MIN_PIX,
)
from .hankel import (
    HN_KNOTS,
    HN_MAX,
    HN_MIN,
    LOGQ_MAX,
    LOGQ_MIN,
    Q_KNOTS,
    ensure_hankel_table,
)

_INV_LN10 = np.float32(1.0 / np.log(10.0))
_DN = np.float32((HN_MAX - HN_MIN) / (HN_KNOTS - 1))
_DQ = np.float32((LOGQ_MAX - LOGQ_MIN) / (Q_KNOTS - 1))
_Q_MIN = np.float32(10.0**LOGQ_MIN)
_PRIOR_SIG = np.asarray(PRIOR_SIG, dtype=np.float32)


def fft_size(stamp_s: int) -> int:
    """Return the padded FFT side ``F = 2 * S`` for stamp size ``S``."""
    return 2 * int(stamp_s)


def kgrid(fft_n: int) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(kx, ky)`` angular frequency grids for ``rfft2`` of size F."""
    ky = 2.0 * np.pi * np.fft.fftfreq(fft_n)
    kx = 2.0 * np.pi * np.fft.rfftfreq(fft_n)
    ky_g, kx_g = np.meshgrid(ky, kx, indexing="ij")
    return kx_g.astype(np.float32), ky_g.astype(np.float32)


def precompute_psf_k(psf: np.ndarray, fft_n: int) -> np.ndarray:
    """Transform odd centred PSF stamps ``(..., P, P)`` to ``rfft2``."""
    p_arr = np.asarray(psf, dtype=np.float32)
    p_size = p_arr.shape[-1]
    p_arr = p_arr / np.maximum(
        np.sum(p_arr, axis=(-2, -1), keepdims=True),
        1e-30,
    )
    pad_lo = fft_n // 2 - p_size // 2
    pad_hi = fft_n - p_size - pad_lo
    pad_width = [(0, 0)] * (p_arr.ndim - 2) + [
        (pad_lo, pad_hi),
        (pad_lo, pad_hi),
    ]
    padded = np.pad(p_arr, pad_width)
    return np.fft.rfft2(
        np.fft.ifftshift(padded, axes=(-2, -1)),
        axes=(-2, -1),
    ).astype(np.complex64)


def _sersic_amp_and_grad(kx, ky, logre, n, g1, g2, point, tbl):
    """Fourier amplitude and analytic derivatives in ``(logre, n, g1, g2)``."""
    re = np.exp(np.float32(logre))
    g_sq = g1 * g1 + g2 * g2
    denom = max(float(1.0 - g_sq), 1e-3)
    inv = np.float32(1.0 / denom)
    mxx = np.float32(((1.0 + g1) ** 2 + g2 * g2) * inv)
    myy = np.float32(((1.0 - g1) ** 2 + g2 * g2) * inv)
    mxy = np.float32(2.0 * g2 * inv)

    kx2 = kx * kx
    ky2 = ky * ky
    two_kx_ky = 2.0 * kx * ky
    u_raw = mxx * kx2 + mxy * two_kx_ky + myy * ky2
    u_pos = np.maximum(u_raw, np.float32(0.0))
    u_safe = u_pos + np.float32(1e-30)
    q = re * np.sqrt(u_safe)
    logq = np.log10(np.maximum(q, _Q_MIN))

    pn_raw = (n - HN_MIN) / _DN
    pn = float(np.clip(pn_raw, 0.0, HN_KNOTS - 1.0001))
    i0 = int(np.floor(pn))
    fn = np.float32(pn - i0)

    pq_raw = (logq - LOGQ_MIN) / _DQ
    pq = np.clip(pq_raw, 0.0, Q_KNOTS - 1.0001)
    j0 = np.floor(pq).astype(np.int32)
    fq = (pq - j0).astype(np.float32)

    v00 = tbl[i0, j0]
    v01 = tbl[i0, j0 + 1]
    v10 = tbl[i0 + 1, j0]
    v11 = tbl[i0 + 1, j0 + 1]

    val = (1.0 - fn) * ((1.0 - fq) * v00 + fq * v01) + fn * (
        (1.0 - fq) * v10 + fq * v11
    )
    in_q = (q >= _Q_MIN) & (logq <= LOGQ_MAX)
    in_n = (pn_raw >= 0.0) and (pn_raw <= HN_KNOTS - 1.0001)
    if point:
        amp = np.ones_like(kx, dtype=np.float32)
        zero = np.zeros_like(kx, dtype=np.float32)
        return amp, zero, zero, zero, zero

    amp = np.where(
        q < _Q_MIN, 1.0, np.where(logq > LOGQ_MAX, 0.0, val)
    ).astype(np.float32)
    damp_dn = (
        np.where(
            in_q, ((1.0 - fq) * (v10 - v00) + fq * (v11 - v01)) / _DN, 0.0
        )
        if in_n
        else np.zeros_like(amp)
    )
    damp_dlogq = np.where(
        in_q,
        ((1.0 - fn) * (v01 - v00) + fn * (v11 - v10)) / _DQ,
        0.0,
    )

    if (1.0 - g_sq) > 1e-3:
        dmxx_dg1 = np.float32((2.0 * (1.0 + g1) + 2.0 * g1 * mxx) * inv)
        dmxx_dg2 = np.float32(2.0 * g2 * (1.0 + mxx) * inv)
        dmyy_dg1 = np.float32((-2.0 * (1.0 - g1) + 2.0 * g1 * myy) * inv)
        dmyy_dg2 = np.float32(2.0 * g2 * (1.0 + myy) * inv)
        dmxy_dg1 = np.float32(2.0 * g1 * mxy * inv)
        dmxy_dg2 = np.float32((2.0 + 2.0 * g2 * mxy) * inv)
    else:
        dmxx_dg1 = dmxx_dg2 = dmyy_dg1 = dmyy_dg2 = dmxy_dg1 = dmxy_dg2 = (
            np.float32(0.0)
        )

    du_dg1 = dmxx_dg1 * kx2 + dmxy_dg1 * two_kx_ky + dmyy_dg1 * ky2
    du_dg2 = dmxx_dg2 * kx2 + dmxy_dg2 * two_kx_ky + dmyy_dg2 * ky2
    half_inv_ln10 = np.float32(0.5) * _INV_LN10
    dlogq_dg1 = np.where(u_raw > 0.0, half_inv_ln10 * du_dg1 / u_safe, 0.0)
    dlogq_dg2 = np.where(u_raw > 0.0, half_inv_ln10 * du_dg2 / u_safe, 0.0)

    return (
        amp,
        (damp_dlogq * _INV_LN10).astype(np.float32),
        damp_dn.astype(np.float32),
        (damp_dlogq * dlogq_dg1).astype(np.float32),
        (damp_dlogq * dlogq_dg2).astype(np.float32),
    )


def _templates_and_grad(
    theta,
    x0,
    y0,
    point,
    active,
    psf_k,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    with_grad: bool = True,
):
    """Compute templates ``(K, B, S, S)`` and optional Jacobian."""
    n_src = theta.shape[0]
    n_bands = psf_k.shape[0]
    t_out = np.zeros((n_src, n_bands, stamp_s, stamp_s), dtype=np.float32)
    dt_out = (
        np.zeros((n_src, NPAR, n_bands, stamp_s, stamp_s), dtype=np.float32)
        if with_grad
        else None
    )
    for k in range(n_src):
        if not active[k]:
            continue
        dx, dy, logre, n, g1, g2 = theta[k]
        amp, da_dl, da_dn, da_dg1, da_dg2 = _sersic_amp_and_grad(
            kx, ky, logre, n, g1, g2, bool(point[k]), tbl
        )
        ph = kx * (x0[k] + dx) + ky * (y0[k] + dy)
        phase = np.cos(ph) - 1j * np.sin(ph)
        gk = amp * phase
        if with_grad:
            all_k = np.stack(
                [
                    gk,
                    (-1j * kx) * gk,
                    (-1j * ky) * gk,
                    da_dl * phase,
                    da_dn * phase,
                    da_dg1 * phase,
                    da_dg2 * phase,
                ],
                axis=0,
            )
            im = np.fft.irfft2(
                all_k[:, None] * psf_k[None],
                s=(fft_n, fft_n),
                axes=(-2, -1),
            )[:, :, :stamp_s, :stamp_s].astype(np.float32)
            t_out[k] = im[0]
            dt_out[k] = im[1:]
        else:
            im = np.fft.irfft2(
                gk[None] * psf_k,
                s=(fft_n, fft_n),
                axes=(-2, -1),
            )[:, :stamp_s, :stamp_s].astype(np.float32)
            t_out[k] = im
    return t_out, dt_out


def _solve_fluxes(templates, data, ivar, active):
    """Joint linear least-squares fluxes of K sources per band."""
    tw = templates * ivar[None]
    gram = np.einsum("kbp,lbp->bkl", tw, templates)
    rhs = np.einsum("kbp,bp->bk", tw, data)
    diag = np.diagonal(gram, axis1=1, axis2=2)
    dead = (~active)[None, :] | (diag <= 0.0)
    eye = np.eye(templates.shape[0], dtype=templates.dtype)
    gram_reg = gram + eye[None] * np.where(dead, 1.0, 1e-6 * diag)[:, :, None]
    flux = np.linalg.solve(
        gram_reg.astype(np.float64),
        rhs[..., None].astype(np.float64),
    )[..., 0].astype(templates.dtype)
    flux = np.where(dead, 0.0, flux)
    resid = data - np.einsum("bk,kbp->bp", flux, templates)
    chi2b = np.sum(ivar * resid * resid, axis=-1)
    return flux, gram_reg, resid, chi2b


def _augment_sky(templates_flat, active, sky: bool):
    if not sky:
        return templates_flat, active
    ones_t = np.ones(
        (1,) + templates_flat.shape[1:], dtype=templates_flat.dtype
    )
    return np.concatenate([templates_flat, ones_t], axis=0), np.concatenate(
        [active, np.ones(1, dtype=bool)], axis=0
    )


def _clip_theta(theta):
    lo = np.array(
        [-DX_MAX_PIX, -DX_MAX_PIX, np.log(RE_MIN_PIX), N_MIN, -G_MAX, -G_MAX],
        dtype=np.float32,
    )
    hi = np.array(
        [DX_MAX_PIX, DX_MAX_PIX, np.log(RE_MAX_PIX), N_MAX, G_MAX, G_MAX],
        dtype=np.float32,
    )
    clipped = np.clip(theta, lo, hi)
    g_abs = np.hypot(clipped[..., 4], clipped[..., 5])
    scale = np.where(g_abs > G_MAX, G_MAX / np.maximum(g_abs, 1e-6), 1.0)
    clipped[..., 4] *= scale
    clipped[..., 5] *= scale
    return clipped


def _bound_hit_target(theta0) -> bool:
    dx, dy, logre, n, g1, g2 = theta0
    g_abs = float(np.hypot(g1, g2))
    return bool(
        abs(dx) >= DX_MAX_PIX - 1e-3
        or abs(dy) >= DX_MAX_PIX - 1e-3
        or logre <= np.log(RE_MIN_PIX) + 1e-3
        or logre >= np.log(RE_MAX_PIX) - 1e-3
        or n <= N_MIN + 1e-3
        or n >= N_MAX - 1e-3
        or g_abs >= G_MAX - 1e-3
    )


def _eval_lm(
    theta,
    theta0,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    wm,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    sky: bool,
):
    n_src = theta.shape[0]
    t_img, dt_img = _templates_and_grad(
        theta, x0, y0, point, active, psf_k, kx, ky, tbl, stamp_s, fft_n, True
    )
    n_bands = t_img.shape[1]
    t_flat = t_img.reshape(n_src, n_bands, stamp_s * stamp_s)
    ta, act = _augment_sky(t_flat, active, sky)
    flux, gram, resid, chi2b = _solve_fluxes(ta, data, ivar, act)

    prior_res = (theta - theta0) / _PRIOR_SIG
    chi2 = float(
        np.sum(chi2b * wm) + np.sum(prior_res * prior_res * free[:, None])
    )
    dt_flat = dt_img.reshape(n_src, NPAR, n_bands, stamp_s * stamp_s) * (
        active & free
    )[:, None, None, None]
    jac_c = (dt_flat * flux.T[:n_src, None, :, None]).reshape(
        n_src * NPAR, n_bands, stamp_s * stamp_s
    )
    jac_cw = jac_c * (ivar * wm[:, None])[None]
    hess = np.einsum("ibp,jbp->ij", jac_cw, jac_c)
    cross = np.einsum("ibp,kbp->bik", jac_cw, ta)
    gi_cross = np.linalg.solve(
        gram.astype(np.float64),
        np.swapaxes(cross, 1, 2).astype(np.float64),
    ).astype(hess.dtype)
    hess = hess - np.einsum(
        "bik,bkj->ij",
        cross,
        gi_cross / np.maximum(wm, 1e-12)[:, None, None],
    )
    grad = np.einsum("ibp,bp->i", jac_cw, resid)

    pw = (free[:, None] / (_PRIOR_SIG * _PRIOR_SIG)[None, :]).reshape(-1)
    hess = hess + np.diag(np.where(pw > 0.0, pw, 1.0))
    grad = grad - pw * (theta - theta0).reshape(-1)
    return chi2, hess, grad


def _shape_weighted_one(
    theta0_tgt,
    x0_tgt,
    y0_tgt,
    is_point,
    psf_k,
    resid,
    flux_tgt,
    t0_flat,
    ta,
    act,
    cov_f64,
    ivar,
    kx,
    ky,
    stamp_s: int,
    fft_n: int,
    sig_floor: float,
):
    """Deblended elliptical shape-weighted PSF-matched flux and exact variance."""
    n_bands = psf_k.shape[0]
    xc = float(x0_tgt + theta0_tgt[0])
    yc = float(y0_tgt + theta0_tgt[1])
    re_pix = 0.0 if bool(is_point) else float(np.exp(theta0_tgt[2]))
    sig_gal = re_pix / 1.17741002
    g1 = float(theta0_tgt[4])
    g2 = float(theta0_tgt[5])
    g_sq = g1 * g1 + g2 * g2
    inv = 1.0 / max(1.0 - g_sq, 1e-3)
    mxx = ((1.0 + g1) ** 2 + g2 * g2) * inv
    myy = ((1.0 - g1) ** 2 + g2 * g2) * inv
    mxy = 2.0 * g2 * inv

    sf2 = float(sig_floor) ** 2
    sg2 = sig_gal * sig_gal
    cxx = sg2 * mxx + sf2
    cyy = sg2 * myy + sf2
    cxy = sg2 * mxy

    tr = cxx + cyy
    diff = cxx - cyy
    lam_max = 0.5 * (tr + np.sqrt(diff * diff + 4.0 * cxy * cxy))
    sig_cap = stamp_s / 5.5
    cap_scale = min(1.0, (sig_cap * sig_cap) / max(lam_max, 1e-12))
    cxx *= cap_scale
    cyy *= cap_scale
    cxy *= cap_scale
    det_c = max(cxx * cyy - cxy * cxy, 1e-12)

    ph = kx * xc + ky * yc
    quad = cxx * (kx * kx) + 2.0 * cxy * (kx * ky) + cyy * (ky * ky)
    wk = (
        2.0
        * np.pi
        * np.sqrt(det_c)
        * np.exp(-0.5 * quad)
        * (np.cos(ph) - 1j * np.sin(ph))
    )
    pk_ok = np.abs(psf_k) > 1e-3
    pk_conj_safe = np.where(pk_ok, np.conj(psf_k), 1.0 + 0.0j)
    ratio = np.where(pk_ok, wk[None] / pk_conj_safe, 0.0 + 0.0j)
    ker = np.fft.irfft2(ratio, s=(fft_n, fft_n), axes=(-2, -1))[
        :, :stamp_s, :stamp_s
    ].astype(np.float32)
    ker_flat = ker.reshape(n_bands, -1)

    d_clean = np.where(ivar > 0.0, resid, 0.0) + flux_tgt[:, None] * t0_flat
    sw_flux = np.sum(ker_flat * d_clean, axis=-1)

    c_nbr = np.einsum("bp,kbp->bk", ker_flat, ta).astype(np.float64)
    nbr_mask = act.copy()
    nbr_mask[0] = False
    c_nbr = np.where(nbr_mask[None, :], c_nbr, 0.0)
    u_nbr = np.einsum("bkl,bl->bk", cov_f64, c_nbr).astype(np.float32)
    corr_w = ivar * np.einsum("bk,kbp->bp", u_nbr, ta)
    v_eff = np.where(ivar > 0.0, ker_flat - corr_w, 0.0)
    sw_var = np.sum(
        v_eff * v_eff / np.maximum(ivar, 1e-30) * (ivar > 0.0),
        axis=-1,
    )
    return (
        sw_flux.astype(np.float32),
        np.maximum(sw_var, 0.0).astype(np.float32),
    )


def _final_eval(
    theta,
    x0,
    y0,
    point,
    active,
    free,
    psf_k,
    data,
    ivar,
    kx,
    ky,
    tbl,
    stamp_s,
    fft_n,
    sky: bool,
    with_shape_cov: bool = True,
    with_skysig: bool = True,
    sig_floor: float = 0.0,
):
    n_src = theta.shape[0]
    t_img, dt_img = _templates_and_grad(
        theta,
        x0,
        y0,
        point,
        active,
        psf_k,
        kx,
        ky,
        tbl,
        stamp_s,
        fft_n,
        with_grad=with_shape_cov,
    )
    n_bands = t_img.shape[1]
    t_flat = t_img.reshape(n_src, n_bands, stamp_s * stamp_s)
    ta, act = _augment_sky(t_flat, active, sky)
    flux_all, gram, resid, chi2b = _solve_fluxes(ta, data, ivar, act)

    gram_f64 = gram.astype(np.float64)
    cov_f64 = np.linalg.inv(gram_f64)
    dcov_f64 = np.diagonal(cov_f64, axis1=1, axis2=2)
    var_fixed = np.maximum(dcov_f64[:, 0], 1e-30)

    if with_shape_cov and dt_img is not None:
        psig = _PRIOR_SIG.astype(np.float64)
        pw = (
            free[:, None].astype(np.float64) / (psig * psig)[None, :]
        ).reshape(-1)
        dt_flat = dt_img.reshape(n_src, NPAR, n_bands, stamp_s * stamp_s) * (
            active & free
        )[:, None, None, None]
        jac_c = (dt_flat * flux_all[:, :n_src].T[:, None, :, None]).reshape(
            n_src * NPAR, n_bands, stamp_s * stamp_s
        )
        jac_cw = jac_c * ivar[None]
        h_tt = np.einsum("ibp,jbp->ij", jac_cw, jac_c).astype(np.float64)
        h_tt = h_tt + np.diag(np.where(pw > 0.0, pw, 1.0))
        cross = np.einsum("ibp,kbp->bik", jac_cw, ta).astype(np.float64)
        x_mat = np.linalg.solve(gram_f64, np.swapaxes(cross, 1, 2))
        s_theta = h_tt - np.einsum("bik,bkj->ij", cross, x_mat)
        s_theta = 0.5 * (s_theta + s_theta.T) + 1e-12 * np.eye(
            n_src * NPAR, dtype=np.float64
        )
        v_tgt = x_mat[:, 0, :]
        u_tgt = np.linalg.solve(s_theta, v_tgt.T)
        var_shape = np.maximum(np.einsum("bi,ib->b", v_tgt, u_tgt), 0.0)
        var_shape = np.where(np.isfinite(var_shape), var_shape, 0.0)
        var_tot = var_fixed + var_shape
    else:
        var_tot = var_fixed

    npix = np.sum(ivar > 0.0, axis=-1)
    if with_skysig:
        if sky:
            sky_lvl = flux_all[:, n_src]
            sky_var = np.maximum(dcov_f64[:, n_src], 1e-30)
        else:
            ta_s, act_s = _augment_sky(t_flat, active, True)
            f_s, g_s, _, _ = _solve_fluxes(ta_s, data, ivar, act_s)
            cov_s = np.linalg.inv(g_s.astype(np.float64))
            sky_lvl = f_s[:, n_src]
            sky_var = np.maximum(cov_s[:, n_src, n_src], 1e-30)
        skysig = np.where(
            npix > 0,
            sky_lvl / np.sqrt(sky_var).astype(np.float32),
            0.0,
        ).astype(np.float32)
    else:
        skysig = np.zeros(n_bands, dtype=np.float32)

    flux = flux_all[:, :n_src]
    t0 = np.maximum(t_flat[0], 0.0)
    norm = np.maximum(np.sum(t0, axis=-1), 1e-12)
    flux_others = flux.copy()
    flux_others[:, 0] = 0.0
    others = np.einsum("bk,kbp->bp", flux_others, t_flat)

    res = dict(
        flux=flux[:, 0].astype(np.float32),
        flux_ivar=(1.0 / var_fixed).astype(np.float32),
        flux_var_tot=var_tot.astype(np.float32),
        flux_ivar_iso=gram[:, 0, 0].astype(np.float32),
        sky_level=(
            flux_all[:, n_src].astype(np.float32)
            if sky
            else np.zeros(n_bands, dtype=np.float32)
        ),
        skysig=skysig,
        chi2b=chi2b.astype(np.float32),
        npix=npix.astype(np.int32),
        rchisq=(np.sum(t0 * ivar * resid * resid, axis=-1) / norm).astype(
            np.float32
        ),
        fracflux=(
            np.sum(t0 * others, axis=-1)
            / np.maximum(flux[:, 0] * np.sum(t0 * t0, axis=-1), 1e-30)
        ).astype(np.float32),
        fracmasked=(np.sum(t0 * (ivar <= 0.0), axis=-1) / norm).astype(
            np.float32
        ),
        fracin=np.sum(t0, axis=-1).astype(np.float32),
        resid=resid.reshape(-1, stamp_s, stamp_s).astype(np.float32),
        model=(data - resid).reshape(-1, stamp_s, stamp_s).astype(np.float32),
    )
    if with_shape_cov:
        eff_floor = float(sig_floor) if sig_floor > 0.0 else (0.7 / 0.1857)
        sw_flux, sw_var = _shape_weighted_one(
            theta[0],
            x0[0],
            y0[0],
            point[0],
            psf_k,
            resid,
            flux[:, 0],
            t_flat[0],
            ta,
            act,
            cov_f64,
            ivar,
            kx,
            ky,
            stamp_s,
            fft_n,
            eff_floor,
        )
        res["sw_flux"] = sw_flux
        res["sw_var"] = sw_var
    return res


def fit_scenes(
    data: np.ndarray,
    ivar: np.ndarray,
    psf_k: np.ndarray,
    psf_index: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    theta0: np.ndarray,
    point: np.ndarray,
    active: np.ndarray,
    free: np.ndarray | None = None,
    morph_bands: np.ndarray | None = None,
    n_iter: int = 12,
    chunk: int | None = None,
    keep_images: bool = False,
    sky: bool = False,
    sig_w: np.ndarray | None = None,
    device=None,
    sig_floor: float = 0.0,
) -> dict[str, np.ndarray]:
    """Fit ``N`` multi-band scenes in pure NumPy (exact CPU fallback).

    With ``sig_w``, also measures GAaP photometry, on the stamp less the sky
    fitted under ``sky=True``.
    """
    del chunk, device
    n_scenes, n_bands, stamp_s, _ = data.shape
    fft_n = fft_size(stamp_s)
    kx, ky = kgrid(fft_n)
    tbl = ensure_hankel_table()["s_hat"].astype(np.float32)
    wm = (
        np.ones(n_bands, dtype=np.float32)
        if morph_bands is None
        else np.asarray(morph_bands, dtype=np.float32)
    )
    free_arr = active if free is None else free
    psfk_np = np.asarray(psf_k, dtype=np.complex64)

    records = []
    for idx in range(n_scenes):
        d_flat = data[idx].astype(np.float32).reshape(n_bands, -1)
        w_flat = ivar[idx].astype(np.float32).reshape(n_bands, -1)
        pk = psfk_np[int(psf_index[idx])]
        th0 = theta0[idx].astype(np.float32)
        xa = x0[idx].astype(np.float32)
        ya = y0[idx].astype(np.float32)
        pt = point[idx].astype(bool)
        ac = active[idx].astype(bool)
        fr = free_arr[idx].astype(bool)

        theta = th0.copy()
        chi2, hess, grad = _eval_lm(
            theta, th0, xa, ya, pt, ac, fr, pk, d_flat, w_flat, wm, kx, ky,
            tbl, stamp_s, fft_n, sky,
        )
        lam = np.float32(1e-2)
        n_acc = 0
        for _ in range(n_iter):
            dh = np.maximum(np.diag(hess), 1e-12)
            step = np.linalg.solve(
                (hess + np.diag(lam * dh)).astype(np.float64),
                grad.astype(np.float64),
            ).astype(np.float32).reshape(theta.shape)
            step = np.where(np.isfinite(step), step, 0.0)
            trial = _clip_theta(theta + step)
            c2_new, h_new, g_new = _eval_lm(
                trial, th0, xa, ya, pt, ac, fr, pk, d_flat, w_flat, wm, kx, ky,
                tbl, stamp_s, fft_n, sky,
            )
            if np.isfinite(c2_new) and c2_new < chi2:
                theta, chi2, hess, grad = trial, c2_new, h_new, g_new
                lam = np.float32(np.clip(lam * 0.3, 1e-6, 1e8))
                n_acc += 1
            else:
                lam = np.float32(np.clip(lam * 8.0, 1e-6, 1e8))

        out = _final_eval(
            theta, xa, ya, pt, ac, fr, pk, d_flat, w_flat, kx, ky, tbl,
            stamp_s, fft_n, sky=sky, with_shape_cov=True, with_skysig=True,
            sig_floor=sig_floor,
        )
        pt_psf = pt.copy()
        pt_psf[0] = True
        pout = _final_eval(
            theta, xa, ya, pt_psf, ac, fr, pk, d_flat, w_flat, kx, ky, tbl,
            stamp_s, fft_n, sky=sky, with_shape_cov=False, with_skysig=False,
        )
        out.update(
            theta=theta,
            chi2=np.float32(chi2),
            n_acc=np.int32(n_acc),
            bound_hit=np.bool_(_bound_hit_target(theta[0])),
            psf_flux=pout["flux"],
            psf_flux_ivar=pout["flux_ivar"],
            psf_chi2=pout["chi2b"],
            psf_rchisq=pout["rchisq"],
        )
        if not keep_images:
            out.pop("resid", None)
            out.pop("model", None)
        records.append(out)

    res = {k: np.stack([r[k] for r in records], axis=0) for k in records[0]}
    if sig_w is not None:
        # GAaP sums every pixel that holds light, masked or not, so the sky
        # comes off those; blank pixels stay zero.
        sky_stamps = res["sky_level"][:, :, None, None] * (data != 0.0)
        res["gaap"], res["gaap_err"] = gaap_photometry(
            data - sky_stamps, ivar, psf_k, psf_index, x0[:, 0], y0[:, 0], sig_w
        )
    return res


def gaap_photometry(
    data: np.ndarray,
    ivar: np.ndarray,
    psf_k: np.ndarray,
    psf_index: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    sig_w: np.ndarray,
    chunk: int = 2048,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute ideal pixel-PSF GAaP fluxes and errors in pure NumPy."""
    del chunk
    n_scenes, n_bands, stamp_s, _ = data.shape
    fft_n = fft_size(stamp_s)
    kx, ky = kgrid(fft_n)
    psfk_np = np.asarray(psf_k, dtype=np.complex64)
    k2 = kx * kx + ky * ky

    gaap_flux = np.zeros((n_scenes, n_bands), dtype=np.float32)
    gaap_err = np.zeros((n_scenes, n_bands), dtype=np.float32)
    for idx in range(n_scenes):
        sw = float(sig_w[idx])
        ph = kx * float(x0[idx]) + ky * float(y0[idx])
        wk = (
            2.0
            * np.pi
            * (sw * sw)
            * np.exp(-0.5 * (sw * sw) * k2)
            * (np.cos(ph) - 1j * np.sin(ph))
        )
        pk = psfk_np[int(psf_index[idx])]
        pk_ok = np.abs(pk) > 1e-3
        pk_safe = np.where(pk_ok, np.conj(pk), 1.0 + 0.0j)
        ratio = np.where(pk_ok, wk[None] / pk_safe, 0.0 + 0.0j)
        ker = np.fft.irfft2(ratio, s=(fft_n, fft_n), axes=(-2, -1))[
            :, :stamp_s, :stamp_s
        ].astype(np.float32)
        d = data[idx]
        v = ivar[idx]
        gaap_flux[idx] = np.sum(d * ker, axis=(-2, -1))
        gv = np.sum(
            ker * ker / np.maximum(v, 1e-30) * (v > 0.0),
            axis=(-2, -1),
        )
        gaap_err[idx] = np.sqrt(np.maximum(gv, 0.0))
    return gaap_flux, gaap_err
