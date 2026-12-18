"""Object-by-object parity of the ngmix backends on synthetic multi-epoch stamps.

Builds CFIS-like multi-epoch objects (51x51 stamps, per-epoch WCS with
flips, rotations and distortion, PSF stamps drawn off centre, masked
pixels), runs :func:`do_ngmix_metacal` with ``backend="stock"`` and
``backend="numba"`` on the same stamps, and writes per-object results to an
``.npz`` for comparison. Also compares the metacal images of the two engines
directly, epoch by epoch.

Usage: python ngmix_backend_parity.py N_OBJ OUT.npz [METACAL_NOISE]
"""

import sys
import time

import galsim
import metacal
import ngmix
import numpy as np
from ngmix.metacal.fitgauss_target_psf import get_fitgauss_target_psf

from shapepipe.modules.ngmix_package import ngmix as sp
from shapepipe.modules.ngmix_package import numba_metacal as nm

DIM = 51
SCALE = 0.187


def make_object(seed, snr=None, e=None):
    """A synthetic multi-epoch object; ``snr`` and ``|e|`` drawn unless given."""
    rng = np.random.RandomState(seed)
    n_epoch = rng.randint(2, 7)
    hlr = rng.uniform(0.25, 0.9)
    snr_draw = 10 ** rng.uniform(np.log10(8), np.log10(200))
    g_gal = rng.normal(scale=0.25, size=2).clip(-0.7, 0.7)
    snr = snr_draw if snr is None else snr
    if e is not None:
        g_gal = e * g_gal / np.hypot(*g_gal)
    gal0 = galsim.Exponential(half_light_radius=hlr).shear(g1=g_gal[0], g2=g_gal[1])
    stamp = sp.Postage_stamp()
    clean = []
    for e in range(n_epoch):
        flip = rng.choice([-1.0, 1.0])
        theta = rng.uniform(-0.02, 0.02)
        dist = rng.normal(scale=0.01, size=2)
        jm = SCALE * np.array([[flip, 0.0], [0.0, 1.0]]) @ np.array(
            [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
        ) @ np.array([[1 + dist[0], dist[1]], [dist[1], 1 - dist[0]]])
        wcs = galsim.JacobianWCS(jm[0, 0], jm[0, 1], jm[1, 0], jm[1, 1])
        psf = galsim.Moffat(beta=2.5, fwhm=rng.uniform(0.5, 0.85)).shear(
            g1=rng.normal(scale=0.03), g2=rng.normal(scale=0.03)
        )
        psf_off = rng.uniform(-0.5, 0.5, size=2)  # [row, col]
        psf_im = psf.drawImage(
            nx=DIM, ny=DIM, wcs=wcs, offset=galsim.PositionD(psf_off[1], psf_off[0])
        ).array
        off = rng.uniform(-0.5, 0.5, size=2)
        # The module places the galaxy origin at offset - psf_offset: the
        # object sits at the stamp centre + offset in the image.
        gal_im = galsim.Convolve(gal0, psf).drawImage(
            nx=DIM, ny=DIM, wcs=wcs, offset=galsim.PositionD(off[1], off[0])
        ).array
        clean.append(gal_im)
        stamp.jacobs.append(wcs)
        stamp.psfs.append(psf_im)
        stamp.psf_offsets.append(psf_off)
        stamp.offsets.append(off)
        stamp.epoch_names.append(f"e{e}")
    sigma = np.sqrt(sum((c ** 2).sum() for c in clean)) / snr
    for c in clean:
        flag = np.zeros((DIM, DIM), dtype=np.int32)
        if rng.uniform() < 0.3:
            r0, c0 = rng.randint(0, DIM, size=2)
            flag[r0:r0 + 3, :] = 1 if rng.uniform() < 0.5 else 0
            flag[:, c0:c0 + 2] = 1
        stamp.gals.append(c + rng.normal(scale=sigma, size=c.shape))
        stamp.weights.append(np.full((DIM, DIM), 1.0 / sigma ** 2))
        stamp.flags.append(flag)
        stamp.bkg_rms.append(np.full((DIM, DIM), sigma))
    meta = dict(n_epoch=n_epoch, hlr=hlr, snr=snr, g1=g_gal[0], g2=g_gal[1])
    return stamp, meta


def run(stamp, backend, seed, noise):
    """One backend on one object. ``stock_tight`` is stock with ngmix's LM
    tolerances (ftol = xtol = 1e-5) tightened to 1e-10, to tell convergence
    noise from a difference in what is computed."""
    lm = ngmix.fitting.fitters.DEFAULT_LM_PARS
    lm.update(ftol=1e-10 if backend == "stock_tight" else 1e-5,
              xtol=1e-10 if backend == "stock_tight" else 1e-5)
    backend = "stock" if backend == "stock_tight" else backend
    rng = np.random.RandomState(seed)
    prior = sp.get_prior(SCALE, rng)
    t0 = time.perf_counter()
    res, reconv, orig = sp.do_ngmix_metacal(
        stamp, prior, rng, metacal_psf="fitgauss",
        metacal_noise=noise, backend=backend,
    )
    dt = time.perf_counter() - t0
    out = {}
    for t in sp.METACAL_TYPES:
        f = res[t]
        out[f"{t}_flags"] = sp.get_type_flags(f)
        for k in ("T", "T_err", "flux", "flux_err", "s2n"):
            out[f"{t}_{k}"] = f.get(k, np.nan)
        g = np.asarray(f.get("g", (np.nan, np.nan)))
        gc = np.asarray(f.get("g_cov", np.full((2, 2), np.nan)))
        out[f"{t}_g1"], out[f"{t}_g2"] = g
        out[f"{t}_g1_err"], out[f"{t}_g2_err"] = np.sqrt(gc[0, 0]), np.sqrt(gc[1, 1])
    for fam, d in (("reconv", reconv), ("orig", orig)):
        out[f"psf_{fam}_g1"], out[f"psf_{fam}_g2"] = d["g_psf"]
        out[f"psf_{fam}_T"] = d["T_psf"]
        out[f"psf_{fam}_g1_err"] = d["g_psf_err"][0]
        out[f"psf_{fam}_T_err"] = d["T_psf_err"]
        out[f"psf_{fam}_n_epoch"] = d["n_epoch"]
    out["time"] = dt
    return out


def image_parity(stamp, seed, noise):
    """Max |numba - metacal| over epochs and the 5 images, relative to the peak.

    Returns the image difference with each engine's own reconvolution sigma,
    with the stock sigma imposed on the numba engine (the operator alone),
    and the max relative difference of the two sigmas.
    """
    rng = np.random.RandomState(seed)
    worst = [0.0, 0.0, 0.0]  # images (own sigma), images (stock sigma), sigma
    for e in range(len(stamp.gals)):
        obs = sp.make_ngmix_observation(
            stamp.gals[e], stamp.weights[e], stamp.flags[e], stamp.psfs[e],
            stamp.jacobs[e], rng, bkg_rms=stamp.bkg_rms[e],
            offset=stamp.offsets[e], psf_offset=stamp.psf_offsets[e],
            metacal_noise=noise,
        )
        tpsf = get_fitgauss_target_psf(
            obs.psf.copy(), rng=rng, flux=float(obs.psf.image.sum())
        )
        ref = metacal.metacal_obs(
            obs=obs, noise_filter=metacal.FusionFilter(full=noise == "fusion_full"),
            noise_kernel=metacal.DeltaImpulse(), target_psf=tpsf, rng=rng,
            types=sp.METACAL_TYPES,
        )
        jac = obs.jacobian
        jmat = np.array([[jac.dudcol, jac.dudrow], [jac.dvdcol, jac.dvdrow]])
        ims, sig, _ = nm.metacal_epoch(obs.image, obs.noise, obs.psf.image, jmat, noise)
        same, _, _ = nm.metacal_epoch(
            obs.image, obs.noise, obs.psf.image, jmat, noise,
            sigma_target=tpsf.sigma * (1 + 2 * nm.SHEAR_STEP),
        )
        for i, t in enumerate(sp.METACAL_TYPES):
            peak = np.abs(ref[t].image).max()
            worst[0] = max(worst[0], np.abs(ims[i] - ref[t].image).max() / peak)
            worst[1] = max(worst[1], np.abs(same[i] - ref[t].image).max() / peak)
        worst[2] = max(worst[2], abs(sig / (tpsf.sigma * (1 + 2 * nm.SHEAR_STEP)) - 1))
    return worst


def main():
    n_obj, path = int(sys.argv[1]), sys.argv[2]
    noise = sys.argv[3] if len(sys.argv) > 3 else "fusion"
    rows = []
    for i in range(n_obj):
        stamp, meta = make_object(1000 + i)
        row = dict(meta)
        for backend in ("stock", "stock_tight", "numba"):
            try:
                r = run(stamp, backend, 7 + i, noise)
            except Exception as err:  # an object the backend fails on
                print(f"obj {i} {backend}: {type(err).__name__}: {err}")
                r = {}
            row.update({f"{backend}_{k}": v for k, v in r.items()})
        if noise != "fixnoise":
            (row["image_maxrel"], row["image_maxrel_same_sigma"],
             row["sigma_reconv_rel"]) = image_parity(stamp, 99 + i, noise)
        rows.append(row)
        print(i, {k: row.get(k) for k in (
            "snr", "stock_noshear_g1", "stock_tight_noshear_g1", "numba_noshear_g1",
            "stock_noshear_g1_err", "numba_noshear_g1_err",
            "stock_time", "numba_time", "image_maxrel",
            "image_maxrel_same_sigma", "sigma_reconv_rel")}, flush=True)
    keys = sorted(set().union(*rows))
    np.savez(path, **{k: np.array([r.get(k, np.nan) for r in rows]) for k in keys})


if __name__ == "__main__":
    main()
