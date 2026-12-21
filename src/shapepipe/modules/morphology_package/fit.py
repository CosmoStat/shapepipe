"""BATCHED JAX MORPHOLOGY FITS.

Each target is fitted in two steps. The Tractor scene fit
(:func:`shapepipe.modules.tractor_package.jax_backend.fit_scenes`) gives the
neighbours' positions and shapes. Holding those fixed, the neighbours' fluxes
are linear parameters, so they are projected out of the data and of every
target template once, and each target model is then a small non-linear
least-squares problem in the target's own parameters.

The target's Sersic index has a flat prior inside its bounds. The Tractor's
prior (n = 1.2 +- 1.5) is harmless for photometry but would pull faint
spheroids towards discs here.

"""

from __future__ import annotations

import numpy as np

from shapepipe.modules.tractor_package import jax_backend as tractor_jax
from shapepipe.modules.tractor_package.constants import (
    DX_MAX_PIX,
    G_MAX,
    N_MAX,
    N_MIN,
    RE_MAX_PIX,
    RE_MIN_PIX,
)
from shapepipe.modules.tractor_package.hankel import ensure_hankel_table

import jax  # noqa: E402  (tractor_jax sets the JAX configuration)
import jax.numpy as jnp  # noqa: E402

# Target parameters: (dx, dy, log r_e [pix], n, g1, g2, fracdev).
NPAR = 7
_LO = np.array(
    [-DX_MAX_PIX, -DX_MAX_PIX, np.log(RE_MIN_PIX), N_MIN, -G_MAX, -G_MAX, 0.0],
    dtype=np.float32,
)
_HI = np.array(
    [DX_MAX_PIX, DX_MAX_PIX, np.log(RE_MAX_PIX), N_MAX, G_MAX, G_MAX, 1.0],
    dtype=np.float32,
)
# Prior inverse variances: position 1 px, log r_e 1.5, ellipticity 0.25 per
# component (the Tractor's); none on n or fracdev.
_PRIOR = np.array(
    [1.0, 1.0, 1.0 / 1.5**2, 0.0, 16.0, 16.0, 0.0], dtype=np.float32
)
# Free parameters of each non-linear model.
_FREE_REX = np.array([1, 1, 1, 0, 0, 0, 0], dtype=bool)
_FREE_EXPDEV = np.array([1, 1, 1, 0, 1, 1, 0], dtype=bool)
_FREE_SER = np.array([1, 1, 1, 1, 1, 1, 0], dtype=bool)
_FREE_BDF = np.array([1, 1, 1, 0, 1, 1, 1], dtype=bool)

# Smallest starting r_e [pix]: below it the profile is flat in log r_e and a
# fit cannot grow.
_RE_START_MIN = 1.0

# x64 is on, so untyped arrays would promote the fit to float64.
_ZERO = np.zeros(1, dtype=np.float32)

_COMPILED: dict[tuple, object] = {}


def _profile(par, kx, ky, tbl):
    """Fourier amplitude of the target and its shape derivatives.

    ``(1 - fracdev) S_n + fracdev S_4``: two profiles of the same half-light
    radius and ellipticity, so ``fracdev`` is the fraction of the total flux
    in the de Vaucouleurs component.
    """
    _, _, logre, n, g1, g2, frac = par
    no = jnp.zeros((), dtype=bool)
    a, a_l, a_n, a_1, a_2 = tractor_jax._sersic_amp_and_grad(
        kx, ky, logre, n, g1, g2, no, tbl
    )
    b, b_l, _, b_1, b_2 = tractor_jax._sersic_amp_and_grad(
        kx, ky, logre, jnp.float32(4.0), g1, g2, no, tbl
    )
    f, h = frac, 1.0 - frac
    return h * a + f * b, (
        h * a_l + f * b_l,
        h * a_n,
        h * a_1 + f * b_1,
        h * a_2 + f * b_2,
        b - a,
    )


def _phase(par, x0, y0, kx, ky):
    ph = kx * (x0 + par[0]) + ky * (y0 + par[1])
    return jnp.cos(ph) - 1j * jnp.sin(ph)


def _image(gk, psf_k, stamp_s, fft_n):
    im = jnp.fft.irfft2(gk * psf_k, s=(fft_n, fft_n), axes=(-2, -1))
    return im[..., :stamp_s, :stamp_s].reshape(gk.shape[:-2] + (-1,))


def _projector(nbr, data_w):
    """Remove the span of the weighted neighbour templates ``(K, P)``."""
    gram = nbr @ nbr.T
    diag = jnp.diagonal(gram)
    gram = gram + jnp.diag(jnp.where(diag > 0.0, 1e-6 * diag, 1.0))
    chol = jnp.linalg.cholesky(gram.astype(jnp.float64))

    def coeff(vec):
        rhs = (vec @ nbr.T).astype(jnp.float64)
        return jax.scipy.linalg.cho_solve((chol, True), rhs.T).T.astype(
            jnp.float32
        )

    def project(vec):
        return vec - coeff(vec) @ nbr

    return coeff, project, project(data_w)


def _fit_model(start, free, x0, y0, centre, psf_k, sw, dperp, project, grid,
               n_iter):
    """Levenberg-Marquardt fit of one model with bound constraints."""
    kx, ky, tbl, stamp_s, fft_n = grid
    lo, hi, prior = jnp.asarray(_LO), jnp.asarray(_HI), jnp.asarray(_PRIOR)

    def evaluate(par):
        amp, dshape = _profile(par, kx, ky, tbl)
        phase = _phase(par, x0, y0, kx, ky)
        gk = amp * phase
        stack = jnp.stack(
            [gk, -1j * kx * gk, -1j * ky * gk] + [d * phase for d in dshape]
        )
        tmpl = project(_image(stack, psf_k, stamp_s, fft_n) * sw)
        t, dt = tmpl[0], tmpl[1:]
        tt = jnp.maximum(t @ t, 1e-30)
        flux = (t @ dperp) / tt
        resid = dperp - flux * t
        like = resid @ resid
        # Jacobian with the flux marginalised.
        jac = flux * (dt - ((dt @ t) / tt)[:, None] * t)
        dpar = par - centre
        hess = jac @ jac.T + jnp.diag(prior)
        grad = jac @ resid - prior * dpar
        return like, like + jnp.sum(prior * dpar**2), hess, grad, flux

    def clip(par):
        par = jnp.clip(par, lo, hi)
        g = jnp.sqrt(par[4] ** 2 + par[5] ** 2)
        shrink = jnp.minimum(1.0, G_MAX / jnp.maximum(g, 1e-6))
        return par.at[4:6].multiply(shrink)

    def restrict(par, hess, grad):
        """Freeze fixed parameters and those pushed against a bound."""
        held = (~free) | ((par <= lo) & (grad < 0)) | ((par >= hi) & (grad > 0))
        keep = ~held
        hess = jnp.where(keep[:, None] & keep[None, :], hess, 0.0)
        return hess + jnp.diag(held.astype(hess.dtype)), jnp.where(
            keep, grad, 0.0
        )

    def step(state, _):
        par, best, lam, last = state
        _, cost, hess, grad, _ = best
        h, g = restrict(par, hess, grad)
        damp = jnp.diag(lam * jnp.maximum(jnp.diagonal(h), 1e-12))
        delta = jnp.linalg.solve(
            (h + damp).astype(jnp.float64), g.astype(jnp.float64)
        ).astype(jnp.float32)
        trial = clip(par + jnp.where(jnp.isfinite(delta), delta, 0.0))
        new = evaluate(trial)
        ok = jnp.isfinite(new[1]) & (new[1] < cost) & (new[4] > 0.0)
        gain = jnp.where(ok, cost - new[1], 0.0)
        best = jax.tree.map(lambda a, b: jnp.where(ok, a, b), new, best)
        lam = jnp.clip(jnp.where(ok, lam * 0.2, lam * 6.0), 1e-6, 1e8)
        return (jnp.where(ok, trial, par), best, lam, gain), None

    start = clip(start)
    state = (start, evaluate(start), jnp.float32(1e-2), jnp.float32(0.0))
    (par, best, _, gain), _ = jax.lax.scan(step, state, None, length=n_iter)
    like, cost, hess, _, flux = best
    return dict(par=par, chi2=like, cost=cost, hess=hess, flux=flux, gain=gain)


def _sigma(hess, free, idx):
    """Marginal error of parameter ``idx`` over the other free parameters."""
    keep = jnp.asarray(free)
    h = jnp.where(keep[:, None] & keep[None, :], hess, 0.0)
    h = h + jnp.diag((~keep).astype(h.dtype))
    cov = jnp.linalg.inv(h.astype(jnp.float64) + 1e-9 * jnp.eye(NPAR))
    return jnp.sqrt(jnp.maximum(cov[idx, idx], 0.0)).astype(jnp.float32)


def _pick(a, b):
    """The lower-cost of two fits of the same model."""
    return jax.tree.map(lambda x, y: jnp.where(a["cost"] <= b["cost"], x, y),
                        a, b)


def _growth_radii(image, good, x, y, total, fractions, stamp_s):
    """Radii enclosing fractions of ``total`` in circular apertures [pix].

    SExtractor's ``FLUX_RADIUS`` definition: the first radius where the growth
    curve reaches the fraction. Masked pixels are filled with the mean of the
    good pixels in their annulus. NaN where the curve never gets there.
    """
    yy, xx = jnp.asarray(
        np.mgrid[0:stamp_s, 0:stamp_s], dtype=jnp.float32
    )
    r = jnp.sqrt((xx - x) ** 2 + (yy - y) ** 2).ravel()
    edges = 0.25 * jnp.arange(2 * stamp_s + 1, dtype=jnp.float32)
    # Pixel coverage of a circle, linear across the pixel it cuts.
    cover = jnp.clip(edges[:, None] + 0.5 - r[None, :], 0.0, 1.0)
    # A radius below half a pixel covers part of the central pixel only.
    cover = jnp.minimum(cover, jnp.pi * edges[:, None] ** 2)
    ring = jnp.diff(cover, axis=0)
    area = ring.sum(axis=1)
    seen = ring @ good
    flux = ring @ (image * good) * area / jnp.maximum(seen, 1e-6)
    curve = jnp.concatenate([_ZERO, jnp.cumsum(flux)]) / total

    def first(frac):
        above = curve[1:] >= frac
        i = jnp.argmax(above)
        c0, c1 = curve[i], curve[i + 1]
        w = (frac - c0) / jnp.where(c1 > c0, c1 - c0, 1.0)
        return jnp.where(above.any(), edges[i] + 0.25 * w, jnp.nan)

    return jax.vmap(first)(jnp.asarray(fractions, dtype=jnp.float32))


def _spread_model(image, ivar, phi, gal):
    """SExtractor's ``SPREAD_MODEL`` and its error (Desai et al. 2012)."""
    gp, pp = gal @ (ivar * image), phi @ (ivar * image)
    gw, pw = gal @ (ivar * phi), phi @ (ivar * phi)
    gg = gal @ (ivar * gal)
    safe = jnp.where(pp > 0.0, pp, jnp.nan)
    var = (pp**2 * gg + gp**2 * pw - 2.0 * gp * pp * gw) / safe**4
    return gp / safe - gw / pw, jnp.sqrt(jnp.maximum(var, 0.0))


def _fit_target(theta, x0, y0, active, psf_k, psf_re, data, ivar, flux_auto,
                fractions, grid, n_iter):
    """All models and non-parametric quantities of one target."""
    kx, ky, tbl, stamp_s, fft_n = grid
    d, w = data.ravel(), ivar.ravel()
    sw = jnp.sqrt(w)
    others = active.at[0].set(False)

    def neighbour(th, a, b):
        par = jnp.concatenate([th, _ZERO])
        amp, _ = _profile(par, kx, ky, tbl)
        return _image(amp * _phase(par, a, b, kx, ky), psf_k, stamp_s, fft_n)

    nbr = jax.vmap(neighbour)(theta, x0, y0) * others[:, None]
    coeff, project, dperp = _projector(nbr * sw, d * sw)

    x, y = x0[0], y0[0]
    scene = jnp.concatenate([theta[0], _ZERO])
    logre = jnp.maximum(scene[2], np.float32(np.log(_RE_START_MIN)))
    centre = jnp.zeros(NPAR, jnp.float32).at[2].set(logre)
    base = scene.at[2].set(logre)
    start3 = jnp.stack([
        base.at[3].set(1.0).at[4:6].set(0.0),
        base.at[3].set(1.0),
        base.at[3].set(4.0),
    ])
    free3 = jnp.asarray(np.stack([_FREE_REX, _FREE_EXPDEV, _FREE_EXPDEV]))

    def run(start, free):
        return _fit_model(start, free, x, y, centre, psf_k, sw, dperp, project,
                          grid, n_iter)

    first = jax.vmap(run)(start3, free3)
    row = lambda tree, i: jax.tree.map(lambda v: v[i], tree)  # noqa: E731
    rex, exp, dev = (row(first, i) for i in range(3))
    # SER and BDF start from both fixed-profile solutions, which they contain,
    # so neither can end up worse than EXP or DEV.
    start4 = jnp.stack([
        exp["par"], dev["par"],
        exp["par"], dev["par"].at[3].set(1.0).at[6].set(1.0),
    ])
    free4 = jnp.asarray(
        np.stack([_FREE_SER, _FREE_SER, _FREE_BDF, _FREE_BDF])
    )
    second = jax.vmap(run)(start4, free4)
    ser = _pick(row(second, 0), row(second, 1))
    bdf = _pick(row(second, 2), row(second, 3))

    # Point source: Gauss-Newton in position, keeping the best step.
    def point(par):
        phase = _phase(par, x, y, kx, ky)
        t = project(_image(
            jnp.stack([phase, -1j * kx * phase, -1j * ky * phase]),
            psf_k, stamp_s, fft_n) * sw)
        tt = jnp.maximum(t[0] @ t[0], 1e-30)
        flux = (t[0] @ dperp) / tt
        resid = dperp - flux * t[0]
        jac = flux * (t[1:] - ((t[1:] @ t[0]) / tt)[:, None] * t[0])
        hess = jac @ jac.T + jnp.eye(2, dtype=jnp.float32)
        delta = jnp.linalg.solve(hess, jac @ resid - par[:2])
        return resid @ resid, delta

    def point_step(par, _):
        chi2, delta = point(par)
        return par.at[:2].add(jnp.clip(delta, -0.5, 0.5)), (chi2, par)

    _, (psf_chi2s, psf_pars) = jax.lax.scan(
        point_step, scene.at[6].set(0.0), None, length=6
    )
    i_psf = jnp.argmin(psf_chi2s)
    psf_par = psf_pars[i_psf]

    def template(par):
        amp, _ = _profile(par, kx, ky, tbl)
        return _image(amp * _phase(par, x, y, kx, ky), psf_k, stamp_s, fft_n)

    # Neighbour-subtracted image: neighbour fluxes with the target's Sersic
    # model present, so its light is not absorbed by them.
    t_ser = template(ser["par"])
    clean = d - coeff((d - ser["flux"] * t_ser) * sw) @ nbr
    resid = (clean - ser["flux"] * t_ser) * sw
    t_pos = jnp.maximum(t_ser, 0.0)
    rchisq = (t_pos @ resid**2) / jnp.maximum(t_pos.sum(), 1e-12)

    radii = _growth_radii(clean, (w > 0.0).astype(jnp.float32), x, y,
                          flux_auto, fractions, stamp_s)
    phi = _image(_phase(psf_par, x, y, kx, ky), psf_k, stamp_s, fft_n)
    # Exponential disc of scale length FWHM / 16 convolved with the PSF.
    disc = psf_par.at[2].set(jnp.log(psf_re)).at[3].set(1.0)
    disc = disc.at[4:6].set(0.0)
    spread, spread_err = _spread_model(clean, w, phi, template(disc))

    models = (rex, exp, dev, ser)
    ser_par = ser["par"]
    g = jnp.sqrt(ser_par[4] ** 2 + ser_par[5] ** 2)
    return dict(
        chi2=jnp.stack([psf_chi2s[i_psf]] + [m["chi2"] for m in models]),
        chi2_null=dperp @ dperp,
        npix=jnp.sum(w > 0.0),
        flux=ser["flux"],
        logre=ser_par[2],
        n=ser_par[3],
        n_err=_sigma(ser["hess"], _FREE_SER, 3),
        g1=ser_par[4],
        g2=ser_par[5],
        fracdev=bdf["par"][6],
        fracdev_err=_sigma(bdf["hess"], _FREE_BDF, 6),
        rchisq=rchisq,
        radii=radii,
        spread=spread,
        spread_err=spread_err,
        gain=jnp.maximum(ser["gain"], bdf["gain"]),
        shape_bound=(
            jnp.any(jnp.abs(ser_par[:2]) >= DX_MAX_PIX - 1e-3)
            | (ser_par[2] <= _LO[2] + 1e-3)
            | (ser_par[2] >= _HI[2] - 1e-3)
            | (g >= G_MAX - 1e-3)
        ),
        n_bound=(ser_par[3] <= N_MIN + 1e-3) | (ser_par[3] >= N_MAX - 1e-3),
    )


def fit_targets(data, ivar, psf_k, psf_index, psf_re, x0, y0, theta, active,
                flux_auto, fractions, n_iter=15, chunk=None):
    """Fit every morphology model to a batch of scenes.

    Parameters
    ----------
    data, ivar : numpy.ndarray
        Stamps ``(N, S, S)``.
    psf_k : jax.Array
        PSF spectra ``(C, F, F // 2 + 1)`` from
        :func:`tractor_jax.precompute_psf_k`.
    psf_index : numpy.ndarray
        Row of ``psf_k`` for each scene ``(N,)``.
    psf_re : numpy.ndarray
        Half-light radius [pix] of the spread-model disc, per PSF ``(C,)``.
    x0, y0 : numpy.ndarray
        Source positions in the stamps ``(N, K)``; the target is source 0.
    theta : numpy.ndarray
        Scene-fit shapes ``(N, K, 6)``.
    active : numpy.ndarray
        Which of the K sources exist ``(N, K)``.
    flux_auto : numpy.ndarray
        Total flux normalising the growth curve ``(N,)``.
    fractions : sequence of float
        Growth-curve flux fractions.
    n_iter : int
        Levenberg-Marquardt iterations per model.
    chunk : int, optional
        Scenes per device call.

    Returns
    -------
    dict of str to numpy.ndarray
        One row per scene.

    """
    n_scene, stamp_s = data.shape[0], data.shape[-1]
    n_src = x0.shape[1]
    fft_n = tractor_jax.fft_size(stamp_s)
    if chunk is None:
        chunk = tractor_jax.chunk_for(stamp_s, max(n_src, 8), 1)
    if n_scene <= chunk // 8:
        chunk = max(chunk // 8, 8)
    fractions = tuple(float(f) for f in fractions)
    key = (stamp_s, n_src, n_iter, fractions, chunk)
    if key not in _COMPILED:
        kx, ky = tractor_jax.kgrid(fft_n)
        tbl = jnp.asarray(ensure_hankel_table()["s_hat"], dtype=jnp.float32)
        grid = (kx, ky, tbl, stamp_s, fft_n)

        def batch(cells, cell_re, idx, *arrays):
            return jax.vmap(
                lambda i, th, a, b, ac, dd, ww, fa: _fit_target(
                    th, a, b, ac, cells[i], cell_re[i], dd, ww, fa,
                    fractions, grid, n_iter,
                )
            )(idx, *arrays)

        _COMPILED[key] = jax.jit(batch)

    arrays = [
        np.asarray(psf_index, dtype=np.int32),
        np.asarray(theta, dtype=np.float32),
        np.asarray(x0, dtype=np.float32),
        np.asarray(y0, dtype=np.float32),
        np.asarray(active, dtype=bool),
        np.asarray(data, dtype=np.float32),
        np.asarray(ivar, dtype=np.float32),
        np.asarray(flux_auto, dtype=np.float32),
    ]
    cell_re = jnp.asarray(psf_re, dtype=jnp.float32)
    out = []
    for lo in range(0, n_scene, chunk):
        # Repeat the last scene to keep one compiled batch shape.
        take = np.minimum(np.arange(lo, lo + chunk), n_scene - 1)
        res = _COMPILED[key](psf_k, cell_re, *(a[take] for a in arrays))
        n_real = min(chunk, n_scene - lo)
        out.append({k: np.asarray(v)[:n_real] for k, v in res.items()})
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]}
