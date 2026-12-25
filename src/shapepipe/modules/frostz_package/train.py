r"""TRAIN FROSTZ PHOTO-Z WEIGHTS ON OWN PHOTOMETRY AND PUBLIC SPECTRA.

Builds a self-contained physical galaxy SED template bank from public FSPS
models (EAZY ``fsps_QSF_12_v3`` and ``corr_sfhz_13``) and SVO filter curves,
trains zero points, per-band error scales and floors, rest-frame spline
corrections and a two-component magnitude-dependent redshift prior (deep fields
plus all spectra) on ShapePipe's own photometry, computes r-band spectral
moments ``(b_ln, V_DCR)`` on the corrected SEDs, and writes a single
``frostz_bundle.npz`` file.

Usage::

    python -m shapepipe.modules.frostz_package.train build-templates \\
        --work-dir work/ --out work/templates_fsps512.npz

    python -m shapepipe.modules.frostz_package.train train \\
        --templates work/templates_fsps512.npz \\
        --spectra master_spectra.parquet \\
        --out frostz_bundle.npz
"""

from __future__ import annotations

import argparse
import hashlib
import time
import urllib.request
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

from shapepipe.modules.frostz_package.frostz import (
    BANDS,
    MAG_PIVOT,
    MAG_RANGE,
)
from shapepipe.modules.jax_psf_package.chromatic import (
    spectral_moments_from_sed,
)

N_GROUPS = 6
LAM_MAX_REST_UM = 1.2
KNOT_STEP = 0.05
PRIOR_KEYS = ("lnw", "pc", "pd", "pal", "pz0", "pzk", "pdb")

SVO_IDS = {
    "u": "CFHT/MegaCam.u",
    "g": "Subaru/HSC.g",
    "r": "CFHT/MegaCam.r",
    "i": "PAN-STARRS/PS1.i",
    "z": "Subaru/HSC.z",
    "z2": "PAN-STARRS/PS1.z",
}

EAZY_RAW = (
    "https://raw.githubusercontent.com/gbrammer/eazy-photoz/master/templates"
)
QSF_FILES = tuple(f"fsps_QSF_12_v3_{i:03d}.dat" for i in range(1, 13))
SFHZ_FILES = (
    "corr_sfhz_13_bin0_av0.01.fits",
    "corr_sfhz_13_bin0_av0.25.fits",
    "corr_sfhz_13_bin0_av0.50.fits",
    "corr_sfhz_13_bin0_av1.00.fits",
    "corr_sfhz_13_bin1_av0.01.fits",
    "corr_sfhz_13_bin1_av0.25.fits",
    "corr_sfhz_13_bin1_av0.50.fits",
    "corr_sfhz_13_bin1_av1.00.fits",
    "corr_sfhz_13_bin2_av0.01.fits",
    "corr_sfhz_13_bin2_av0.50.fits",
    "corr_sfhz_13_bin2_av1.00.fits",
    "corr_sfhz_13_bin3_av0.01.fits",
    "corr_sfhz_13_bin3_av0.50.fits",
)


def redshift_grid(z_max=3.5, step=0.008):
    """Return the redshift nodes, uniform in ``ln(1 + z)``."""
    return np.expm1(np.arange(np.log(1.005), np.log1p(z_max), step))


def igm_transmission(lam_obs_um, z):
    """Return the Madau (1995) mean Lyman-series transmission."""
    lam = lam_obs_um * 1e4
    tau = np.zeros_like(lam)
    for line, coeff in (
        (1216.0, 0.0036),
        (1026.0, 0.0017),
        (973.0, 0.0012),
        (950.0, 0.00093),
    ):
        tau += np.where(
            lam < line * (1 + z), coeff * (lam / line) ** 3.46, 0.0
        )
    return np.exp(-tau)


def r_band_moments(wave, f_nu, z_grid):
    """Return ``(b_ln, V_DCR)`` of every template at every redshift node.

    Uses the same function as the PSF stars, so both sit on one scale.
    """
    f_lam = f_nu / wave**2
    b_ln = np.empty((len(z_grid), len(f_nu)), np.float32)
    v_dcr = np.empty_like(b_ln)
    for iz, z in enumerate(z_grid):
        for k, sed in enumerate(f_lam):
            mom = spectral_moments_from_sed(wave * 1e3, sed, redshift=z)
            b_ln[iz, k], v_dcr[iz, k] = mom["b_ln"], mom["v_dcr_45"]
    return b_ln, v_dcr


def _calzetti_k(wave_um: np.ndarray) -> np.ndarray:
    """Calzetti et al. (2000) dust attenuation curve k(lambda), R_V = 4.05."""
    w = np.clip(wave_um, 0.0912, 2.2)
    k = np.where(
        w < 0.63,
        2.659 * (-2.156 + 1.509 / w - 0.198 / (w**2) + 0.011 / (w**3)) + 4.05,
        2.659 * (-1.857 + 1.040 / w) + 4.05,
    )
    return np.maximum(k, 0.0)


def _norm_fnu(wave_um: np.ndarray, f_nu: np.ndarray) -> np.ndarray:
    optical = (wave_um > 0.4) & (wave_um < 1.0)
    ref = np.median(f_nu[:, optical], axis=1, keepdims=True)
    return np.maximum(f_nu / np.maximum(ref, 1e-30), 1e-8)


def fetch_public_inputs(work_dir: Path) -> tuple[Path, Path]:
    """Download SVO UNIONS filter curves and EAZY FSPS templates if absent."""
    filt_dir = work_dir / "filters"
    eazy_dir = work_dir / "eazy_templates"
    filt_dir.mkdir(parents=True, exist_ok=True)
    eazy_dir.mkdir(parents=True, exist_ok=True)

    for svo_id in SVO_IDS.values():
        dest = filt_dir / f"{svo_id.replace('/', '_')}.dat"
        if not dest.is_file():
            url = f"https://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id={svo_id}"
            txt = urllib.request.urlopen(url, timeout=30).read().decode()
            lines = [
                ln
                for ln in txt.splitlines()
                if ln.strip() and not ln.startswith("#")
            ]
            np.savetxt(dest, np.loadtxt(lines), fmt="%.2f %.6e")

    for fn in QSF_FILES:
        dest = eazy_dir / fn
        if not dest.is_file():
            urllib.request.urlretrieve(f"{EAZY_RAW}/fsps_full/{fn}", dest)

    for fn in SFHZ_FILES:
        dest = eazy_dir / fn
        if not dest.is_file():
            urllib.request.urlretrieve(f"{EAZY_RAW}/sfhz/{fn}", dest)

    return filt_dir, eazy_dir


def build_template_library(
    filt_dir: Path,
    eazy_dir: Path,
    out_path: Path,
    seed: int = 20261224,
) -> Path:
    """Build the 512-member physical FSPS SED library and response cube."""
    from astropy.io import fits

    wave_um = np.geomspace(0.0912, LAM_MAX_REST_UM, 1200)
    wave_a = wave_um * 1e4

    qsf = []
    for fn in QSF_FILES:
        w, fl = np.loadtxt(eazy_dir / fn, unpack=True)
        qsf.append(np.interp(wave_a, w, fl * (w**2), left=0.0, right=0.0))
    qsf = _norm_fnu(wave_um, np.array(qsf))

    sfhz = []
    for fn in SFHZ_FILES:
        with fits.open(eazy_dir / fn) as hdu:
            w = hdu[1].data["wave"].astype(float)
            fl = hdu[1].data["flux"].astype(float)
        for iz in range(8):
            sfhz.append(
                np.interp(wave_a, w, fl[:, iz] * (w**2), left=0.0, right=0.0)
            )
    sfhz = _norm_fnu(wave_um, np.array(sfhz))

    rng = np.random.default_rng(seed)
    k_calz = _calzetti_k(wave_um)

    mix_qsf = [
        0.5 * qsf[i] + 0.5 * qsf[j]
        for i in range(12)
        for j in range(i + 1, 12)
    ]
    for _ in range(130):
        m = int(rng.choice([2, 3]))
        idx = rng.choice(12, size=m, replace=False)
        mix_qsf.append(rng.dirichlet(np.full(m, 0.8)) @ qsf[idx])
    mix_qsf = _norm_fnu(wave_um, np.array(mix_qsf))

    mix_sfhz = []
    for _ in range(120):
        m = int(rng.choice([2, 3]))
        idx = rng.choice(len(sfhz), size=m, replace=False)
        mix_sfhz.append(rng.dirichlet(np.full(m, 0.8)) @ sfhz[idx])
    mix_sfhz = _norm_fnu(wave_um, np.array(mix_sfhz))

    base_pool = np.vstack([qsf, sfhz[:78]])
    dusty = []
    for _ in range(80):
        idx = int(rng.integers(0, len(base_pool)))
        ebv = float(rng.uniform(0.05, 0.45))
        dusty.append(base_pool[idx] * (10.0 ** (-0.4 * ebv * k_calz)))
    dusty = _norm_fnu(wave_um, np.array(dusty))

    f_nu_raw = _norm_fnu(
        wave_um, np.vstack([qsf, sfhz, mix_qsf, mix_sfhz, dusty])
    )
    n_tpl = len(f_nu_raw)

    near_uv = f_nu_raw[:, (wave_um > 0.33) & (wave_um < 0.39)].mean(1)
    red = f_nu_raw[:, (wave_um > 0.56) & (wave_um < 0.68)].mean(1)
    rank = np.argsort(np.argsort(-2.5 * np.log10(near_uv / red)))
    group = (rank * N_GROUPS // n_tpl).astype(np.int64)

    z_grid = redshift_grid()
    dln = np.log(wave_um[1] / wave_um[0])
    resp_cube = np.zeros(
        (len(z_grid), len(BANDS), len(wave_um)), dtype=np.float32
    )
    raw_flux = np.zeros((len(z_grid), n_tpl, len(BANDS)), dtype=np.float32)
    for ib, band in enumerate(BANDS):
        table = np.loadtxt(filt_dir / f"{SVO_IDS[band].replace('/', '_')}.dat")
        lam, trans = table[:, 0] / 1e4, np.clip(table[:, 1], 0.0, None)
        norm = np.trapezoid(trans / lam, lam)
        for iz, z in enumerate(z_grid):
            lam_obs = wave_um * (1.0 + z)
            resp = np.interp(lam_obs, lam, trans, left=0.0, right=0.0)
            resp = resp * igm_transmission(lam_obs, z) * dln / norm
            resp_cube[iz, ib] = resp.astype(np.float32)
            raw_flux[iz, :, ib] = (f_nu_raw @ resp).astype(np.float32)

    b_ln, v_dcr = r_band_moments(wave_um, f_nu_raw, z_grid)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_path,
        wave_um=wave_um,
        f_nu_raw=f_nu_raw.astype(np.float32),
        group=group,
        z_grid=z_grid,
        raw_flux=raw_flux,
        b_ln=b_ln,
        v_dcr=v_dcr,
        resp_cube=resp_cube,
    )
    return out_path


def make_hat_basis(wave_um: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Piecewise-linear hat basis ``H [Nw, M]`` in ``ln(wave)``."""
    x = np.log(wave_um)
    knots = np.arange(
        np.log(0.0912), np.log(LAM_MAX_REST_UM) + KNOT_STEP, KNOT_STEP
    )
    m = len(knots)
    basis = np.zeros((len(x), m), dtype=np.float32)
    idx = np.clip(np.searchsorted(knots, x) - 1, 0, m - 2)
    frac = np.clip((x - knots[idx]) / KNOT_STEP, 0.0, 1.0)
    basis[np.arange(len(x)), idx] = (1.0 - frac).astype(np.float32)
    basis[np.arange(len(x)), idx + 1] = frac.astype(np.float32)
    return knots, basis


def _trap_weights(z: np.ndarray) -> np.ndarray:
    w = np.gradient(z)
    w[0] /= 2.0
    w[-1] /= 2.0
    return w.astype(np.float32)


def prep_photometry(
    flux: np.ndarray, err: np.ndarray, ok: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Row-normalised fluxes matching :meth:`FrostzBundle._prep_photometry`."""
    valid = ok & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    f = np.where(valid, flux, 0.0).astype(np.float32)
    e = np.where(valid, err, 1.0).astype(np.float32)
    ref = np.where(valid, np.maximum(np.abs(f), e), 0.0)
    scale = np.maximum(ref.max(axis=1, keepdims=True), 1e-30)
    return (
        (f / scale).astype(np.float32),
        (e / scale).astype(np.float32),
        valid,
    )


def training_weights(
    zs: np.ndarray,
    mag: np.ndarray,
    flatten_z: bool = True,
    flatten_r: bool = True,
    cap_z: float = 10.0,
    cap_r: float = 20.0,
) -> np.ndarray:
    """Return capped inverse-density weights flattening ``ln(1+z)`` and r."""
    w = np.ones(len(zs), dtype=np.float64)
    if flatten_z:
        step = 0.05
        b = np.clip(
            (np.log1p(zs) / step).astype(int), 0, int(np.log1p(1.8) / step)
        )
        cnt = np.bincount(b, minlength=b.max() + 1).astype(float)
        wz = np.minimum(cap_z, cnt.max() / np.maximum(cnt[b], 1.0))
        w *= wz / wz.mean()
    if flatten_r:
        mc = np.clip(mag, *MAG_RANGE)
        b = np.clip(((mc - MAG_RANGE[0]) / 0.5).astype(int), 0, 18)
        cnt = np.bincount(b, minlength=b.max() + 1).astype(float)
        wr = np.minimum(cap_r, cnt.max() / np.maximum(cnt[b], 1.0))
        w *= wr / wr.mean()
    return (w / w.mean()).astype(np.float32)


def lensing_r_weights(
    zs: np.ndarray,
    mag_spec: np.ndarray,
    mag_shear: np.ndarray,
    w_shear: np.ndarray,
    flatten_z: bool = True,
    cap_z: float = 10.0,
    cap_r: float = 25.0,
) -> np.ndarray:
    """Reweight spectra to the shear-weighted r-magnitude distribution."""
    w = np.ones(len(zs), dtype=np.float64)
    if flatten_z:
        step = 0.05
        b = np.clip(
            (np.log1p(zs) / step).astype(int), 0, int(np.log1p(1.8) / step)
        )
        cnt = np.bincount(b, minlength=b.max() + 1).astype(float)
        wz = np.minimum(cap_z, cnt.max() / np.maximum(cnt[b], 1.0))
        w *= wz / wz.mean()
    edges = np.arange(MAG_RANGE[0], MAG_RANGE[1] + 0.01, 0.25)
    ok_sh = np.isfinite(mag_shear) & np.isfinite(w_shear) & (w_shear > 0)
    hl = np.histogram(
        np.clip(mag_shear[ok_sh], *MAG_RANGE), edges, weights=w_shear[ok_sh]
    )[0]
    hl = hl / max(hl.sum(), 1e-12)
    m_sp = np.clip(
        np.where(np.isfinite(mag_spec), mag_spec, MAG_PIVOT), *MAG_RANGE
    )
    bb = np.clip(np.digitize(m_sp, edges) - 1, 0, len(edges) - 2)
    hs = np.bincount(bb, weights=w, minlength=len(edges) - 1)
    hs = hs / max(hs.sum(), 1e-12)
    wl = w * hl[bb] / np.maximum(hs[bb], 1e-6)
    wl = np.minimum(wl / max(wl.mean(), 1e-12), cap_r)
    return (wl / max(wl.mean(), 1e-12)).astype(np.float32)


class FrostzTrainer:
    """JAX trainer for frostz likelihood parameters and redshift priors."""

    def __init__(self, lib_path: str | Path):
        data = np.load(lib_path)
        self.wave_um = data["wave_um"].astype(np.float64)
        self.f_nu_raw = np.asarray(data["f_nu_raw"], dtype=np.float32)
        self.ln_t0 = jnp.asarray(
            np.log(np.maximum(self.f_nu_raw, 1e-12)), dtype=jnp.float32
        )
        self.group = np.asarray(data["group"], dtype=np.int64)
        self.group_j = jnp.asarray(self.group, dtype=jnp.int32)
        self.z_grid = np.asarray(data["z_grid"], dtype=np.float64)
        self.z_grid_j = jnp.asarray(self.z_grid, dtype=jnp.float32)
        self.ln_z_j = jnp.log(self.z_grid_j)
        self.u_grid = np.log1p(self.z_grid)
        self.b_ln = np.asarray(data["b_ln"], dtype=np.float32)
        self.v_dcr = np.asarray(data["v_dcr"], dtype=np.float32)
        self.resp_cube = jnp.asarray(data["resp_cube"], dtype=jnp.float32)
        self.raw_flux_j = jnp.asarray(data["raw_flux"], dtype=jnp.float32)

        self.n_template = self.f_nu_raw.shape[0]
        self.nz = len(self.z_grid)
        self.knots, basis = make_hat_basis(self.wave_um)
        self.n_knots = len(self.knots)
        self.basis_j = jnp.asarray(basis, dtype=jnp.float32)
        self.lntw_j = jnp.asarray(
            np.log(_trap_weights(self.z_grid)), dtype=jnp.float32
        )
        self.g_mask = jnp.asarray(
            self.group[None, :] == np.arange(N_GROUPS)[:, None],
            dtype=jnp.bool_,
        )

    def init_params(self, sig0: float = 0.035) -> dict[str, np.ndarray]:
        """Return initial parameter dictionary."""
        return dict(
            g=np.zeros(len(BANDS), dtype=np.float32),
            lnalpha=np.zeros(len(BANDS), dtype=np.float32),
            lnsig=np.full(len(BANDS), np.log(sig0), dtype=np.float32),
            a0=np.zeros(self.n_knots, dtype=np.float32),
            ag=np.zeros((N_GROUPS, self.n_knots), dtype=np.float32),
            ak=np.zeros((self.n_template, self.n_knots), dtype=np.float32),
            lnw=np.zeros(self.n_template, dtype=np.float32),
            pc=np.zeros(N_GROUPS, dtype=np.float32),
            pd=np.zeros(N_GROUPS, dtype=np.float32),
            pal=np.full(N_GROUPS, np.log(2.0), dtype=np.float32),
            pz0=np.full(N_GROUPS, 0.5, dtype=np.float32),
            pzk=np.full(N_GROUPS, 0.1, dtype=np.float32),
            pdb=np.zeros(N_GROUPS, dtype=np.float32),
        )

    def _phi(self, params, use_a0: bool, use_ag: bool, use_ak: bool):
        g = params["g"].at[2].set(0.0)
        if not (use_a0 or use_ag or use_ak):
            return (
                self.raw_flux_j
                * jnp.exp(jnp.clip(g, -0.5, 0.5))[None, None, :]
            )
        delta = jnp.zeros((self.n_template, self.n_knots), dtype=jnp.float32)
        if use_a0:
            delta = delta + (params["a0"] - jnp.mean(params["a0"]))[None, :]
        if use_ag:
            delta = delta + params["ag"][self.group_j]
        if use_ak:
            delta = delta + params["ak"]
        sed = jnp.exp(self.ln_t0 + jnp.clip(delta @ self.basis_j.T, -3.0, 3.0))
        return (
            jnp.einsum("zbw,kw->zkb", self.resp_cube, sed)
            * jnp.exp(jnp.clip(g, -0.5, 0.5))[None, None, :]
        )

    def _ln_prior(self, params, mag, prior_mode: str):
        if prior_mode == "flat":
            lnw = params["lnw"] - jax.scipy.special.logsumexp(params["lnw"])
            return lnw[None, None, :]
        dm = jnp.clip(mag, *MAG_RANGE)[:, None] - MAG_PIVOT
        ln_g = params["pc"][None, :] + params["pd"][None, :] * dm
        ln_g = ln_g - jax.scipy.special.logsumexp(ln_g, axis=1, keepdims=True)
        al = jnp.exp(jnp.clip(params["pal"], -2.2, 2.2))[None, None, :]
        beta = al * jnp.exp(jnp.clip(params["pdb"], -1.2, 1.2))[None, None, :]
        z0 = jnp.maximum(
            jax.nn.softplus(
                params["pz0"][None, :] + params["pzk"][None, :] * dm
            ),
            0.02,
        )[:, None, :]
        lpz = (
            al * self.ln_z_j[None, :, None]
            - (self.z_grid_j[None, :, None] / z0) ** beta
        )
        lpz = lpz - jax.scipy.special.logsumexp(
            lpz + self.lntw_j[None, :, None], axis=1, keepdims=True
        )
        gnorm = jax.scipy.special.logsumexp(
            jnp.where(self.g_mask, params["lnw"][None, :], -1e9), axis=1
        )
        ln_mem = params["lnw"] - gnorm[self.group_j]
        return (ln_g[:, None, :] + lpz)[:, :, self.group_j] + ln_mem[
            None, None, :
        ]

    def fit_stage(
        self,
        flux: np.ndarray,
        err: np.ndarray,
        ok: np.ndarray,
        mag: np.ndarray,
        zs: np.ndarray,
        weights: np.ndarray,
        learn: tuple[str, ...],
        init: dict[str, np.ndarray] | None = None,
        prior_mode: str = "flat",
        epochs: int = 30,
        batch_size: int = 256,
        lr: float = 6e-3,
        lam_cond: float = 1.0,
        lam_gen: float = 1.0,
        clip_cond: float = 8.0,
        clip_gen: float = 30.0,
        tau: float = 0.25,
        tau_s: float = 0.05,
        tau0: float = 0.5,
        tau_s0: float = 0.15,
        tau_g: float = 0.15,
        tau_w: float = 2.5,
        seed: int = 0,
    ) -> dict[str, np.ndarray]:
        """Optimize selected parameters using mini-batch Adam with decay."""
        f_s, e_s, ok_b = prep_photometry(flux, err, ok)
        n_obj = len(zs)
        u_t = np.log1p(np.clip(zs, self.z_grid[0], self.z_grid[-1] - 1e-6))
        jt = np.clip(
            np.searchsorted(self.u_grid, u_t) - 1, 0, self.nz - 2
        ).astype(np.int32)
        fr = np.clip(
            (u_t - self.u_grid[jt]) / (self.u_grid[jt + 1] - self.u_grid[jt]),
            0.0,
            1.0,
        ).astype(np.float32)
        nb = np.maximum(ok_b.sum(1), 1).astype(np.float32)

        lset = set(learn)
        use_a0 = ("a0" in lset) or (
            init is not None and np.any(init["a0"] != 0)
        )
        use_ag = ("ag" in lset) or (
            init is not None and np.any(init["ag"] != 0)
        )
        use_ak = ("ak" in lset) or (
            init is not None and np.any(init["ak"] != 0)
        )

        base = self.init_params() if init is None else init
        params = {
            k: jnp.asarray(v, dtype=jnp.float32) for k, v in base.items()
        }

        key_lr: dict[str, float] = {}
        if "g" in lset:
            key_lr["g"] = 1.0
        if "err" in lset:
            key_lr["lnalpha"] = 1.0
            key_lr["lnsig"] = 1.0
        for k in ("a0", "ag", "ak"):
            if k in lset:
                key_lr[k] = 1.0
        if "w" in lset:
            key_lr["lnw"] = 3.0
        if "prior" in lset:
            for k in ("pc", "pd", "pal", "pz0", "pzk"):
                key_lr[k] = 3.0
            if "tail" in lset:
                key_lr["pdb"] = 2.0

        frozen_lik = len(lset - {"w", "prior", "tail"}) == 0
        rng = np.random.default_rng(seed)
        bs = min(batch_size, n_obj)
        n_steps = max(1, epochs * max(1, n_obj // bs))

        if frozen_lik:
            phi = self._phi(params, use_a0, use_ag, use_ak)
            flux_t = phi.reshape(-1, len(BANDS)).T
            flux2_t = (phi * phi).reshape(-1, len(BANDS)).T
            err_scale = jnp.exp(jnp.clip(params["lnalpha"], -0.5, 1.5))
            err_floor = jnp.exp(jnp.clip(params["lnsig"], -5.5, -0.8))

            @jax.jit
            def _lzk_batch(fb, eb, okb):
                var = jnp.where(
                    okb,
                    jnp.maximum(
                        (eb * err_scale[None, :]) ** 2
                        + (jnp.maximum(fb, 0.0) * err_floor[None, :]) ** 2,
                        1e-12,
                    ),
                    1.0,
                )
                ivar = jnp.where(okb, 1.0 / var, 0.0)
                wf = jnp.where(okb, fb, 0.0) * ivar
                c0 = jnp.sum(wf * jnp.where(okb, fb, 0.0), axis=1)
                num = (wf @ flux_t).reshape(-1, self.nz, self.n_template)
                den = jnp.maximum(
                    (ivar @ flux2_t).reshape(-1, self.nz, self.n_template),
                    1e-30,
                )
                sa = jax.lax.rsqrt(den)
                am = jnp.maximum(num * sa * sa, sa)
                c2 = c0[:, None, None] - 2.0 * am * num + (am * am) * den
                return -0.5 * c2 + jnp.log(
                    jnp.clip(sa / jnp.maximum(am, 1e-30), 1e-5, 1.0)
                )

            lzk_all = np.empty(
                (n_obj, self.nz, self.n_template), dtype=np.float32
            )
            for s in range(0, n_obj, 256):
                e_idx = min(n_obj, s + 256)
                arr = np.asarray(
                    _lzk_batch(
                        jnp.asarray(f_s[s:e_idx]),
                        jnp.asarray(e_s[s:e_idx]),
                        jnp.asarray(ok_b[s:e_idx]),
                    ),
                    dtype=np.float32,
                )
                arr = arr - np.max(arr, axis=(1, 2), keepdims=True)
                lzk_all[s:e_idx] = np.maximum(arr, -1e4)

            @jax.jit
            def _step_frozen(
                p, m_opt, v_opt, step_i, lr_now, lzk_b, mag_b, jt_b, fr_b, w_b
            ):
                def loss_fn(p_):
                    lzk_p = lzk_b + self._ln_prior(p_, mag_b, prior_mode)
                    ln_pz = jax.scipy.special.logsumexp(lzk_p, axis=2)
                    rows = jnp.arange(ln_pz.shape[0])
                    lz = (1.0 - fr_b) * ln_pz[rows, jt_b] + fr_b * ln_pz[
                        rows, jt_b + 1
                    ]
                    cond = jnp.maximum(
                        lz
                        - jax.scipy.special.logsumexp(
                            ln_pz + self.lntw_j[None, :], axis=1
                        ),
                        -clip_cond,
                    )
                    gen_p = jnp.maximum(
                        lz - jax.lax.stop_gradient(jnp.max(ln_pz, axis=1)),
                        -clip_cond,
                    )
                    data_loss = -jnp.mean(
                        w_b * (lam_cond * cond + 0.5 * gen_p)
                    )
                    reg = (
                        0.5 * jnp.sum((p_["lnw"] / tau_w) ** 2)
                        + 0.5 * jnp.sum((p_["pc"] / 2.5) ** 2)
                        + 0.5 * jnp.sum((p_["pd"] / 1.0) ** 2)
                        + 0.5 * jnp.sum(((p_["pal"] - 0.5) / 1.2) ** 2)
                        + 0.5 * jnp.sum((p_["pz0"] / 1.5) ** 2)
                        + 0.5 * jnp.sum(((p_["pzk"] - 0.25) / 0.8) ** 2)
                        + 0.5 * jnp.sum((p_["pdb"] / 0.5) ** 2)
                    ) / jnp.float32(max(n_obj, 1))
                    return data_loss + reg

                loss, grads = jax.value_and_grad(loss_fn)(p)
                b1, b2, eps = 0.9, 0.999, 1e-8
                bc1 = 1.0 - b1 ** (step_i + 1)
                bc2 = 1.0 - b2 ** (step_i + 1)
                ok_step = jnp.isfinite(loss)
                new_p, new_m, new_v = dict(p), dict(m_opt), dict(v_opt)
                for k, mult in key_lr.items():
                    g = jnp.where(
                        jnp.isfinite(grads[k]),
                        jnp.clip(grads[k], -10.0, 10.0),
                        0.0,
                    )
                    mk = b1 * m_opt[k] + (1.0 - b1) * g
                    vk = b2 * v_opt[k] + (1.0 - b2) * (g * g)
                    upd = p[k] - (lr_now * mult) * (mk / bc1) / (
                        jnp.sqrt(vk / bc2) + eps
                    )
                    new_m[k] = jnp.where(ok_step, mk, m_opt[k])
                    new_v[k] = jnp.where(ok_step, vk, v_opt[k])
                    new_p[k] = jnp.where(ok_step, upd, p[k])
                return new_p, new_m, new_v, loss

            m_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
            v_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
            step_i = 0
            for _ in range(epochs):
                perm = rng.permutation(n_obj)
                for s in range(0, max(1, n_obj - bs + 1), bs):
                    idx = perm[s : s + bs]
                    warm = min(
                        1.0, (step_i + 1) / max(10, min(80, n_steps // 4))
                    )
                    lr_now = float(
                        lr
                        * warm
                        * 0.5
                        * (
                            1.0
                            + np.cos(np.pi * min(step_i, n_steps) / n_steps)
                        )
                    )
                    params, m_opt, v_opt, _ = _step_frozen(
                        params,
                        m_opt,
                        v_opt,
                        step_i,
                        jnp.float32(lr_now),
                        jnp.asarray(lzk_all[idx]),
                        jnp.asarray(mag[idx], dtype=jnp.float32),
                        jnp.asarray(jt[idx]),
                        jnp.asarray(fr[idx]),
                        jnp.asarray(weights[idx], dtype=jnp.float32),
                    )
                    step_i += 1
        else:

            @jax.jit
            def _step_full(
                p,
                m_opt,
                v_opt,
                step_i,
                lr_now,
                fb,
                eb,
                okb,
                mag_b,
                jt_b,
                fr_b,
                nb_b,
                w_b,
            ):
                def loss_fn(p_):
                    phi = self._phi(p_, use_a0, use_ag, use_ak)
                    err_scale = jnp.exp(jnp.clip(p_["lnalpha"], -0.5, 1.5))
                    err_floor = jnp.exp(jnp.clip(p_["lnsig"], -5.5, -0.8))
                    var = jnp.where(
                        okb,
                        jnp.maximum(
                            (eb * err_scale[None, :]) ** 2
                            + (jnp.maximum(fb, 0.0) * err_floor[None, :]) ** 2,
                            1e-12,
                        ),
                        1.0,
                    )
                    ivar = jnp.where(okb, 1.0 / var, 0.0)
                    wf = jnp.where(okb, fb, 0.0) * ivar
                    c0 = jnp.sum(wf * jnp.where(okb, fb, 0.0), axis=1)
                    ld = jnp.sum(jnp.where(okb, jnp.log(var), 0.0), axis=1)

                    flux_t = phi.reshape(-1, len(BANDS)).T
                    flux2_t = (phi * phi).reshape(-1, len(BANDS)).T
                    num = (wf @ flux_t).reshape(-1, self.nz, self.n_template)
                    den = jnp.maximum(
                        (ivar @ flux2_t).reshape(-1, self.nz, self.n_template),
                        1e-30,
                    )
                    sa = jax.lax.rsqrt(den)
                    am = jnp.maximum(num * sa * sa, sa)
                    c2 = c0[:, None, None] - 2.0 * am * num + (am * am) * den
                    lzk = -0.5 * c2 + jnp.log(
                        jnp.clip(sa / jnp.maximum(am, 1e-30), 1e-5, 1.0)
                    )

                    ln_pz = jax.scipy.special.logsumexp(
                        lzk + self._ln_prior(p_, mag_b, prior_mode), axis=2
                    )
                    rows = jnp.arange(ln_pz.shape[0])
                    lz = (1.0 - fr_b) * ln_pz[rows, jt_b] + fr_b * ln_pz[
                        rows, jt_b + 1
                    ]
                    cond = jnp.maximum(
                        lz
                        - jax.scipy.special.logsumexp(
                            ln_pz + self.lntw_j[None, :], axis=1
                        ),
                        -clip_cond,
                    )
                    gen = jnp.maximum((lz - 0.5 * ld) / nb_b, -clip_gen)
                    data_loss = -jnp.mean(
                        w_b * (lam_cond * cond + lam_gen * gen)
                    )

                    da = (
                        p_["ak"][:, 2:]
                        - 2.0 * p_["ak"][:, 1:-1]
                        + p_["ak"][:, :-2]
                    )
                    dg = (
                        p_["ag"][:, 2:]
                        - 2.0 * p_["ag"][:, 1:-1]
                        + p_["ag"][:, :-2]
                    )
                    d0 = p_["a0"][2:] - 2.0 * p_["a0"][1:-1] + p_["a0"][:-2]
                    reg = (
                        0.5 * jnp.sum((p_["g"] / tau_g) ** 2)
                        + 0.5 * jnp.sum((p_["lnalpha"] / 0.5) ** 2)
                        + 0.5 * jnp.sum(((p_["lnsig"] + 3.4) / 1.5) ** 2)
                        + 0.5 * jnp.sum((p_["a0"] / tau0) ** 2)
                        + 0.5 * jnp.sum((d0 / tau_s0) ** 2)
                        + 0.5 * jnp.sum((p_["ag"] / tau0) ** 2)
                        + 0.5 * jnp.sum((dg / tau_s0) ** 2)
                        + 0.5 * jnp.sum((p_["ak"] / tau) ** 2)
                        + 0.5 * jnp.sum((da / tau_s) ** 2)
                        + 0.5 * jnp.sum((p_["lnw"] / tau_w) ** 2)
                    ) / jnp.float32(max(n_obj, 1))
                    return data_loss + reg

                loss, grads = jax.value_and_grad(loss_fn)(p)
                b1, b2, eps = 0.9, 0.999, 1e-8
                bc1 = 1.0 - b1 ** (step_i + 1)
                bc2 = 1.0 - b2 ** (step_i + 1)
                ok_step = jnp.isfinite(loss)
                new_p, new_m, new_v = dict(p), dict(m_opt), dict(v_opt)
                for k, mult in key_lr.items():
                    g = jnp.where(
                        jnp.isfinite(grads[k]),
                        jnp.clip(grads[k], -10.0, 10.0),
                        0.0,
                    )
                    mk = b1 * m_opt[k] + (1.0 - b1) * g
                    vk = b2 * v_opt[k] + (1.0 - b2) * (g * g)
                    upd = p[k] - (lr_now * mult) * (mk / bc1) / (
                        jnp.sqrt(vk / bc2) + eps
                    )
                    new_m[k] = jnp.where(ok_step, mk, m_opt[k])
                    new_v[k] = jnp.where(ok_step, vk, v_opt[k])
                    new_p[k] = jnp.where(ok_step, upd, p[k])
                new_p["g"] = new_p["g"].at[2].set(0.0)
                new_p["lnalpha"] = jnp.clip(new_p["lnalpha"], -0.5, 1.5)
                new_p["lnsig"] = jnp.clip(new_p["lnsig"], -5.5, -0.8)
                return new_p, new_m, new_v, loss

            m_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
            v_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
            step_i = 0
            for _ in range(epochs):
                perm = rng.permutation(n_obj)
                for s in range(0, max(1, n_obj - bs + 1), bs):
                    idx = perm[s : s + bs]
                    warm = min(
                        1.0, (step_i + 1) / max(10, min(100, n_steps // 4))
                    )
                    lr_now = float(
                        lr
                        * warm
                        * 0.5
                        * (
                            1.0
                            + np.cos(np.pi * min(step_i, n_steps) / n_steps)
                        )
                    )
                    params, m_opt, v_opt, _ = _step_full(
                        params,
                        m_opt,
                        v_opt,
                        step_i,
                        jnp.float32(lr_now),
                        jnp.asarray(f_s[idx]),
                        jnp.asarray(e_s[idx]),
                        jnp.asarray(ok_b[idx]),
                        jnp.asarray(mag[idx], dtype=jnp.float32),
                        jnp.asarray(jt[idx]),
                        jnp.asarray(fr[idx]),
                        jnp.asarray(nb[idx]),
                        jnp.asarray(weights[idx], dtype=jnp.float32),
                    )
                    step_i += 1

        out = {
            k: np.array(v, dtype=np.float32, copy=True)
            for k, v in params.items()
        }
        out["g"][2] = 0.0
        out["a0"] = out["a0"] - np.mean(out["a0"])
        out["flux"] = np.asarray(
            self._phi(
                {k: jnp.asarray(v) for k, v in out.items()},
                use_a0,
                use_ag,
                use_ak,
            ),
            dtype=np.float32,
        )
        return out

    def fit_hier_prior(
        self,
        flux: np.ndarray,
        err: np.ndarray,
        ok: np.ndarray,
        mag: np.ndarray,
        weights: np.ndarray,
        init: dict[str, np.ndarray],
        learn_w: bool = False,
        learn_tail: bool = False,
        epochs: int = 6,
        batch_size: int = 512,
        lr: float = 6e-3,
        clip_ev: float = 100.0,
        tau_w: float = 2.5,
        seed: int = 0,
    ) -> dict[str, np.ndarray]:
        """Fit the magnitude-dependent prior on unlabelled photometry.

        Maximises the shear-weighted marginal log-likelihood over ``(z, k)``
        with the template likelihood frozen.
        """
        f_s, e_s, ok_b = prep_photometry(flux, err, ok)
        good = (
            (ok_b.sum(1) >= 3)
            & np.isfinite(mag)
            & np.isfinite(weights)
            & (weights > 0)
        )
        f_s, e_s, ok_b = f_s[good], e_s[good], ok_b[good]
        mag_f = mag[good].astype(np.float32)
        w_f = (weights[good] / np.mean(weights[good])).astype(np.float32)
        n_obj = len(mag_f)

        use_a0 = bool(np.any(init["a0"] != 0))
        use_ag = bool(np.any(init["ag"] != 0))
        use_ak = bool(np.any(init["ak"] != 0))
        params = {
            k: jnp.asarray(v, dtype=jnp.float32) for k, v in init.items()
        }

        key_lr = {k: 1.0 for k in ("pc", "pd", "pal", "pz0", "pzk")}
        if learn_tail:
            key_lr["pdb"] = 1.0
        if learn_w:
            key_lr["lnw"] = 1.0

        phi = self._phi(params, use_a0, use_ag, use_ak)
        flux_t = phi.reshape(-1, len(BANDS)).T
        flux2_t = (phi * phi).reshape(-1, len(BANDS)).T
        err_scale = jnp.exp(jnp.clip(params["lnalpha"], -0.5, 1.5))
        err_floor = jnp.exp(jnp.clip(params["lnsig"], -5.5, -0.8))

        @jax.jit
        def _step_hier(p, m_opt, v_opt, step_i, lr_now, fb, eb, okb, mb, wb):
            var = jnp.where(
                okb,
                jnp.maximum(
                    (eb * err_scale[None, :]) ** 2
                    + (jnp.maximum(fb, 0.0) * err_floor[None, :]) ** 2,
                    1e-12,
                ),
                1.0,
            )
            ivar = jnp.where(okb, 1.0 / var, 0.0)
            wf = jnp.where(okb, fb, 0.0) * ivar
            c0 = jnp.sum(wf * jnp.where(okb, fb, 0.0), axis=1)
            num = (wf @ flux_t).reshape(-1, self.nz, self.n_template)
            den = jnp.maximum(
                (ivar @ flux2_t).reshape(-1, self.nz, self.n_template), 1e-30
            )
            sa = jax.lax.rsqrt(den)
            am = jnp.maximum(num * sa * sa, sa)
            c2 = c0[:, None, None] - 2.0 * am * num + (am * am) * den
            lzk_b = jax.lax.stop_gradient(
                -0.5 * c2
                + jnp.log(jnp.clip(sa / jnp.maximum(am, 1e-30), 1e-5, 1.0))
            )

            def loss_fn(p_):
                lp = self._ln_prior(p_, mb, "learnt")
                ev = jax.scipy.special.logsumexp(
                    lzk_b + lp + self.lntw_j[None, :, None], axis=(1, 2)
                )
                ev = jnp.maximum(ev, -clip_ev)
                reg = (
                    0.5 * jnp.sum((p_["lnw"] / tau_w) ** 2)
                    + 0.5 * jnp.sum((p_["pc"] / 2.5) ** 2)
                    + 0.5 * jnp.sum((p_["pd"] / 1.0) ** 2)
                    + 0.5 * jnp.sum(((p_["pal"] - 0.5) / 1.2) ** 2)
                    + 0.5 * jnp.sum((p_["pz0"] / 1.5) ** 2)
                    + 0.5 * jnp.sum(((p_["pzk"] - 0.25) / 0.8) ** 2)
                    + 0.5 * jnp.sum((p_["pdb"] / 0.5) ** 2)
                ) / jnp.float32(max(n_obj, 1))
                return -jnp.mean(wb * ev) + reg

            loss, grads = jax.value_and_grad(loss_fn)(p)
            b1, b2, eps = (
                jnp.float32(0.9),
                jnp.float32(0.999),
                jnp.float32(1e-8),
            )
            st = (step_i + 1).astype(jnp.float32)
            bc1 = jnp.float32(1.0) - b1**st
            bc2 = jnp.float32(1.0) - b2**st
            ok_step = jnp.isfinite(loss)
            new_p, new_m, new_v = dict(p), dict(m_opt), dict(v_opt)
            for k, mult in key_lr.items():
                g = jnp.where(
                    jnp.isfinite(grads[k]),
                    jnp.clip(grads[k], -10.0, 10.0),
                    jnp.float32(0.0),
                ).astype(jnp.float32)
                mk = (b1 * m_opt[k] + (jnp.float32(1.0) - b1) * g).astype(
                    jnp.float32
                )
                vk = (
                    b2 * v_opt[k] + (jnp.float32(1.0) - b2) * (g * g)
                ).astype(jnp.float32)
                upd = (
                    p[k]
                    - (lr_now * jnp.float32(mult))
                    * (mk / bc1)
                    / (jnp.sqrt(vk / bc2) + eps)
                ).astype(jnp.float32)
                new_m[k] = jnp.where(ok_step, mk, m_opt[k]).astype(jnp.float32)
                new_v[k] = jnp.where(ok_step, vk, v_opt[k]).astype(jnp.float32)
                new_p[k] = jnp.where(ok_step, upd, p[k]).astype(jnp.float32)
            return new_p, new_m, new_v, loss

        rng = np.random.default_rng(seed)
        bs = min(batch_size, n_obj)
        n_steps = max(1, epochs * max(1, n_obj // bs))
        m_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
        v_opt = {k: jnp.zeros_like(params[k]) for k in key_lr}
        step_i = 0
        for _ in range(epochs):
            perm = rng.permutation(n_obj)
            for s in range(0, max(1, n_obj - bs + 1), bs):
                idx = perm[s : s + bs]
                warm = min(1.0, (step_i + 1) / max(10, min(100, n_steps // 4)))
                lr_now = float(
                    lr
                    * warm
                    * 0.5
                    * (1.0 + np.cos(np.pi * min(step_i, n_steps) / n_steps))
                )
                params, m_opt, v_opt, _ = _step_hier(
                    params,
                    m_opt,
                    v_opt,
                    jnp.int32(step_i),
                    jnp.float32(lr_now),
                    jnp.asarray(f_s[idx]),
                    jnp.asarray(e_s[idx]),
                    jnp.asarray(ok_b[idx]),
                    jnp.asarray(mag_f[idx]),
                    jnp.asarray(w_f[idx]),
                )
                step_i += 1
        return {
            k: np.array(v, dtype=np.float32, copy=True)
            for k, v in params.items()
        }

    def write_bundle(
        self,
        out_path: Path,
        lik: dict[str, np.ndarray],
        prior0: dict[str, np.ndarray],
        prior1: dict[str, np.ndarray],
        prior_mix: float = 0.5,
        mode: str = "ag",
        corrected_moments: bool = True,
        bank_names: tuple[str, str] = ("own_deep", "own_all"),
    ) -> tuple[int, str]:
        """Write a ``frostz_bundle.npz`` and return ``(size_bytes, md5)``."""
        b_ln, v_dcr = self.b_ln, self.v_dcr
        if corrected_moments and mode in ("a0", "ag", "ak"):
            delta = (lik["a0"] - np.mean(lik["a0"]))[None, :].copy()
            if mode == "ag":
                delta = delta + lik["ag"][self.group]
            elif mode == "ak":
                delta = delta + lik["ak"]
            f_corr = self.f_nu_raw * np.exp(
                np.clip(delta @ np.asarray(self.basis_j).T, -3.0, 3.0)
            )
            b_ln, v_dcr = r_band_moments(self.wave_um, f_corr, self.z_grid)

        out_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            out_path,
            bands=np.array(BANDS),
            bank=np.array(bank_names),
            prior_mix=float(prior_mix),
            z_grid=self.z_grid,
            group=self.group,
            flux=lik["flux"].astype(np.float32),
            b_ln=b_ln.astype(np.float32),
            v_dcr=v_dcr.astype(np.float32),
            err_scale=np.exp(lik["lnalpha"]).astype(np.float32),
            err_floor=np.exp(lik["lnsig"]).astype(np.float32),
            **{
                f"prior0_{k}": prior0[k].astype(np.float32) for k in PRIOR_KEYS
            },
            **{
                f"prior1_{k}": prior1[k].astype(np.float32) for k in PRIOR_KEYS
            },
        )
        raw = out_path.read_bytes()
        return len(raw), hashlib.md5(raw).hexdigest()


def _extract_columns(
    df, flux_prefix: str, err_prefix: str, flux_suffix: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    flux = np.column_stack(
        [
            df[f"{flux_prefix}_{b}{flux_suffix}"].values
            if f"{flux_prefix}_{b}{flux_suffix}" in df.columns
            else np.full(len(df), np.nan)
            for b in BANDS
        ]
    ).astype(np.float64)
    err = np.column_stack(
        [
            df[f"{err_prefix}_{b}{flux_suffix}"].values
            if f"{err_prefix}_{b}{flux_suffix}" in df.columns
            else np.full(len(df), np.nan)
            for b in BANDS
        ]
    ).astype(np.float64)
    ok = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if flux_prefix == "FLUX_SW" and "OK_r" in df.columns:
        ok_col = np.column_stack(
            [
                df[f"OK_{b}"].values.astype(bool)
                if f"OK_{b}" in df.columns
                else np.ones(len(df), dtype=bool)
                for b in BANDS
            ]
        )
        ok = ok & ok_col
    if flux_prefix == "FLUX_SW" and "FLUX_GAAP_r" in df.columns:
        fg = df["FLUX_GAAP_r"].values.astype(np.float64)
        fr = np.where(ok[:, 2] & np.isfinite(fg) & (fg > 0), fg, flux[:, 2])
    else:
        fr = flux[:, 2]
    mag = 23.9 - 2.5 * np.log10(
        np.maximum(np.where(np.isfinite(fr) & (fr > 0), fr, 1e-9), 1e-9)
    )
    return flux, err, ok, mag


def train_from_table(
    templates_path: Path,
    spectra_path: Path,
    out_path: Path,
    flux_prefix: str = "FLUX_AP",
    err_prefix: str = "FLUXERR_AP",
    flux_suffix: str = "_NOSHEAR",
    mode: str = "ak",
    tau: float = 0.12,
    prior_mix: float = 0.5,
    corrected_moments: bool = True,
    unlabeled_path: Path | None = None,
    hier_prior: bool = False,
    joint_fluxes: bool = False,
    seed: int = 0,
) -> tuple[int, str]:
    """Train frostz from matched photometry and spectra.

    When ``unlabeled_path`` is supplied, the likelihood is weighted to match
    the shear-sample r-magnitude distribution while the two-bank redshift
    prior remains purely spectroscopic (50% deep fields, 50% all spectra)
    unless ``hier_prior`` is enabled.
    """
    import pyarrow.parquet as pq

    df = pq.read_table(spectra_path).to_pandas()
    for col in ("in_shear_cut", "in_shear"):
        if col in df.columns:
            df = df[df[col].astype(bool)].reset_index(drop=True)
            break

    flux, err, ok, mag = _extract_columns(
        df, flux_prefix, err_prefix, flux_suffix
    )
    zs = df["zs"].values.astype(np.float64)
    deep_col = "has_deep" if "has_deep" in df.columns else "deep"
    deep = df[deep_col].values.astype(bool)

    trainer = FrostzTrainer(templates_path)
    if unlabeled_path is not None:
        udf = pq.read_table(unlabeled_path).to_pandas()
        fu, eu, oku, magu = _extract_columns(
            udf, flux_prefix, err_prefix, flux_suffix
        )
        wu = (
            udf["shear_w"].values.astype(np.float64)
            if "shear_w" in udf.columns
            else np.ones(len(udf), dtype=np.float64)
        )
        w_lik = lensing_r_weights(zs, mag, magu, wu, flatten_z=True)
        w_spec_prior = (
            lensing_r_weights(zs, mag, magu, wu, flatten_z=False)
            if hier_prior
            else np.ones(len(zs), dtype=np.float32)
        )
    else:
        w_lik = training_weights(zs, mag, flatten_z=True, flatten_r=True)
        w_spec_prior = np.ones(len(zs), dtype=np.float32)

    if joint_fluxes and "FLUX_SW_r" in df.columns:
        f_sw, e_sw, ok_sw, mag_sw = _extract_columns(
            df, "FLUX_SW", "FLUXERR_SW", ""
        )
        w_sw = (
            lensing_r_weights(zs, mag_sw, magu, wu, flatten_z=True)
            if unlabeled_path is not None
            else training_weights(zs, mag_sw, flatten_z=True, flatten_r=True)
        )
        f_l = np.vstack([flux, f_sw])
        e_l = np.vstack([err, e_sw])
        ok_l = np.vstack([ok, ok_sw])
        mag_l = np.concatenate([mag, mag_sw])
        zs_l = np.concatenate([zs, zs])
        w_l = np.concatenate([w_lik, w_sw])
    else:
        f_l, e_l, ok_l, mag_l, zs_l, w_l = flux, err, ok, mag, zs, w_lik

    big = len(zs_l) > 40_000
    bs = 512 if big else 256
    ep_zp, ep_a0, ep_sp = (6, 8, 12) if big else (25, 30, 35)
    lr_sp = 5e-3 if big else 6e-3

    lik = trainer.fit_stage(
        f_l,
        e_l,
        ok_l,
        mag_l,
        zs_l,
        w_l,
        learn=("g", "err", "w"),
        epochs=ep_zp,
        batch_size=bs,
        lr=6e-3,
        seed=seed,
    )
    if mode in ("a0", "ag", "ak"):
        lik = trainer.fit_stage(
            f_l,
            e_l,
            ok_l,
            mag_l,
            zs_l,
            w_l,
            learn=("g", "err", "a0", "w"),
            init=lik,
            epochs=ep_a0,
            batch_size=bs,
            lr=6e-3,
            seed=seed,
        )
    if mode == "ag":
        lik = trainer.fit_stage(
            f_l,
            e_l,
            ok_l,
            mag_l,
            zs_l,
            w_l,
            learn=("g", "err", "a0", "ag", "w"),
            init=lik,
            epochs=ep_sp,
            batch_size=bs,
            lr=lr_sp,
            seed=seed,
        )
    elif mode == "ak":
        lik = trainer.fit_stage(
            f_l,
            e_l,
            ok_l,
            mag_l,
            zs_l,
            w_l,
            learn=("g", "err", "a0", "ak", "w"),
            init=lik,
            epochs=ep_sp,
            batch_size=bs,
            lr=lr_sp,
            tau=tau,
            seed=seed,
        )

    p_deep = trainer.fit_stage(
        flux[deep],
        err[deep],
        ok[deep],
        mag[deep],
        zs[deep],
        np.ones(int(deep.sum()), dtype=np.float32),
        learn=("prior", "w"),
        init=lik,
        prior_mode="learnt",
        epochs=45,
        batch_size=min(128, max(32, int(deep.sum() // 2))),
        lr=8e-3,
        seed=seed + 10,
    )
    p1 = trainer.fit_stage(
        flux,
        err,
        ok,
        mag,
        zs,
        w_spec_prior,
        learn=("prior", "w"),
        init=lik,
        prior_mode="learnt",
        epochs=10 if big else 35,
        batch_size=bs,
        lr=8e-3,
        seed=seed + 20,
    )
    if hier_prior and unlabeled_path is not None:
        p0 = trainer.fit_hier_prior(
            fu,
            eu,
            oku,
            magu,
            wu,
            init=p_deep,
            epochs=6,
            batch_size=512,
            lr=6e-3,
            seed=seed + 30,
        )
        banks = (f"own_{mode}_hier", f"own_{mode}_spec_lr")
    else:
        p0 = p_deep
        banks = (f"own_{mode}_deep", f"own_{mode}_all")
    return trainer.write_bundle(
        out_path,
        lik,
        p0,
        p1,
        prior_mix=prior_mix,
        mode=mode,
        corrected_moments=corrected_moments,
        bank_names=banks,
    )


def main(argv: list[str] | None = None) -> None:
    """CLI entry point for building templates and training frostz weights."""
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_tpl = sub.add_parser(
        "build-templates",
        help="Fetch public SVO filters and EAZY FSPS SEDs into a bank",
    )
    p_tpl.add_argument("--work-dir", type=Path, required=True)
    p_tpl.add_argument("--out", type=Path, required=True)
    p_tpl.add_argument("--seed", type=int, default=20261224)

    p_tr = sub.add_parser(
        "train",
        help="Train frostz weights on own photometry and public spectra",
    )
    p_tr.add_argument("--templates", type=Path, required=True)
    p_tr.add_argument("--spectra", type=Path, required=True)
    p_tr.add_argument("--out", type=Path, required=True)
    p_tr.add_argument("--unlabeled", type=Path, default=None)
    p_tr.add_argument("--hier-prior", action="store_true")
    p_tr.add_argument("--joint-fluxes", action="store_true")
    p_tr.add_argument("--flux-prefix", default="FLUX_AP")
    p_tr.add_argument("--err-prefix", default="FLUXERR_AP")
    p_tr.add_argument("--flux-suffix", default="_NOSHEAR")
    p_tr.add_argument(
        "--mode", choices=("zp_err", "a0", "ag", "ak"), default="ak"
    )
    p_tr.add_argument("--tau", type=float, default=0.12)
    p_tr.add_argument("--prior-mix", type=float, default=0.5)
    p_tr.add_argument(
        "--raw-moments",
        action="store_true",
        help="Compute r-band moments on uncorrected SEDs",
    )
    p_tr.add_argument("--seed", type=int, default=0)

    args = ap.parse_args(argv)
    t0 = time.time()
    if args.cmd == "build-templates":
        filt_dir, eazy_dir = fetch_public_inputs(args.work_dir)
        build_template_library(filt_dir, eazy_dir, args.out, seed=args.seed)
        print(f"wrote {args.out} in {time.time() - t0:.1f}s")
    else:
        size, md5 = train_from_table(
            args.templates,
            args.spectra,
            args.out,
            flux_prefix=args.flux_prefix,
            err_prefix=args.err_prefix,
            flux_suffix=args.flux_suffix,
            mode=args.mode,
            tau=args.tau,
            prior_mix=args.prior_mix,
            corrected_moments=not args.raw_moments,
            unlabeled_path=args.unlabeled,
            hier_prior=args.hier_prior,
            joint_fluxes=args.joint_fluxes,
            seed=args.seed,
        )
        print(
            f"wrote {args.out}: {size} bytes, md5={md5} "
            f"({time.time() - t0:.1f}s)"
        )


if __name__ == "__main__":
    main()
