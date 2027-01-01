"""TRAIN FROSTZ PHOTO-Z WEIGHTS ON OWN PHOTOMETRY AND PUBLIC SPECTRA.

Writes ShapePipe's ``frostz_bundle`` weights as a :class:`frostz.ModelGrid`.
The optimiser, the public FSPS templates and the SVO filter curves are the
``frostz`` package's; here are the survey's six filters, the order in which
zero points, error terms and template corrections are freed, the two redshift
priors (deep fields, and all spectra) and the spectral moments
``(b_ln, v_dcr, b_ln_hsc_g, b_ln_hsc_z)`` of the corrected templates, which set
a galaxy's PSF.

Usage::

    python -m shapepipe.modules.frostz_package.train download --cache work/

    python -m shapepipe.modules.frostz_package.train train \\
        --cache work/ \\
        --spectra master_spectra.parquet \\
        --out frostz_bundle.npz

``download`` only fills the cache, for machines whose compute nodes have no
network.

The table of ``--spectra`` has one row per galaxy with a spectrum:

- ``zs``: spectroscopic redshift.
- ``has_deep`` (or ``deep``): whether it is in a deep field, whose galaxies the
  first prior is learnt from.
- ``FLUX_AP_<band>_NOSHEAR``, ``FLUXERR_AP_<band>_NOSHEAR``: dereddened flux and
  error [uJy] in ``u, g, r, i, z, z2``. A band without a column counts as
  missing. ``--flux-prefix``, ``--err-prefix`` and ``--flux-suffix`` change the
  names; with ``FLUX_SW``, ``OK_<band>`` and ``FLUX_GAAP_r`` are used if present.
- ``in_shear_cut`` (or ``in_shear``), optional: only rows where it is true are
  used.

``--unlabeled`` takes a table of the shear sample with the same flux columns and
optionally its weights ``shear_w``. The spectra then follow its r magnitudes.
"""

from __future__ import annotations

import argparse
import hashlib
import time
from dataclasses import dataclass, replace
from pathlib import Path

import frostz
import numpy as np
from frostz.library import fsps_templates, svo_filters

from .frostz import BANDS, MAG_RANGE
from .moments import LAM_REF_HSC_G_NM, LAM_REF_HSC_Z_NM, spectral_moments_from_sed

SVO_IDS = {
    "u": "CFHT/MegaCam.u",
    "g": "Subaru/HSC.g",
    "r": "CFHT/MegaCam.r",
    "i": "PAN-STARRS/PS1.i",
    "z": "Subaru/HSC.z",
    "z2": "PAN-STARRS/PS1.z",
}
TEMPLATE_SEED = 20261224
KNOT_STEP = 0.05
# Error terms the training starts from, fitted to CLAUDS.
CLAUDS_ERR_SCALE = np.array([1.15, 1.13, 1.20, 1.13, 1.16, 1.15])
CLAUDS_ERR_FLOOR = np.array([0.05, 0.03, 0.025, 0.025, 0.03, 0.03])

# What --mode frees last: nothing, one correction shared by all templates, one
# per colour group, or one per template.
MODES = ("zp_err", "a0", "ag", "ak")

BASE = frostz.TrainConfig(
    lr=6e-3,
    lr_weights=18e-3,
    lam_gen=1.0,
    tau_a0=0.5,
    tau_smooth_a0=0.15,
    tau_smooth=0.05,
    tau_zp=0.15,
    tau_weights=2.5,
    learn_error_scale=True,
    reference_channel=BANDS.index("r"),
    worst_cond=8.0,
    worst_gen=30.0,
)


@dataclass
class Photometry:
    """Fluxes and errors [uJy], usable bands, and r magnitude of the prior."""

    flux: np.ndarray
    err: np.ndarray
    ok: np.ndarray
    mag: np.ndarray

    def __getitem__(self, rows):
        return Photometry(
            self.flux[rows], self.err[rows], self.ok[rows], self.mag[rows]
        )

    def __add__(self, other):
        return Photometry(*(
            np.concatenate([getattr(p, name) for p in (self, other)])
            for name in ("flux", "err", "ok", "mag")
        ))


def redshift_grid():
    """Return the redshift nodes, uniform in ``ln(1 + z)``."""
    return frostz.log_zgrid(z_min=0.005, z_max=3.5, dlnz=0.008)


def starting_point(cache):
    """Return the untrained templates and the six filters, from ``cache``."""
    wave_um, templates = fsps_templates(cache, seed=TEMPLATE_SEED)
    return untrained_bank(wave_um, templates), svo_filters(
        list(SVO_IDS.values()), cache, names=list(SVO_IDS)
    )


def untrained_bank(wave_um, templates):
    """Return a bank of ``templates`` with the starting error terms."""
    bank = frostz.TemplateBank.from_templates(
        wave_um,
        templates,
        len(BANDS),
        normalize=False,
        knot_step=KNOT_STEP,
        error_floor_flux="own",
    )
    bank.log_error_scale = np.log(CLAUDS_ERR_SCALE)
    bank.log_error_floor = np.log(CLAUDS_ERR_FLOOR)
    return bank


def r_band_moments(wave_um, f_nu, z_grid):
    """Return ``(b_ln, V_DCR)`` of every template at every redshift node."""
    f_lam = f_nu / wave_um**2
    b_ln = np.empty((len(z_grid), len(f_nu)), np.float32)
    v_dcr = np.empty_like(b_ln)
    for iz, z in enumerate(z_grid):
        for k, sed in enumerate(f_lam):
            mom = spectral_moments_from_sed(wave_um * 1e3, sed, redshift=z)
            b_ln[iz, k], v_dcr[iz, k] = mom["b_ln"], mom["v_dcr_45"]
    return b_ln, v_dcr


def hsc_band_moment(wave_um, f_nu, z_grid, response, lam_ref_nm):
    """``-<ln(lam / lam_ref_nm)>`` of every template's photons in a Subaru band,
    at every redshift node. ``response`` is that band's ``[n_z, n_wave]``."""
    ln_lam = np.log(wave_um * 1e3 * (1 + z_grid[:, None]) / lam_ref_nm)
    return (-(response * ln_lam) @ f_nu.T / (response @ f_nu.T)).astype(np.float32)


def hsc_g_moment(wave_um, f_nu, z_grid, response):
    """``-<ln(lam / LAM_REF_HSC_G_NM)>`` of every template's photons in Subaru g."""
    return hsc_band_moment(wave_um, f_nu, z_grid, response, LAM_REF_HSC_G_NM)


def _counts_flat(b, cap):
    """Weights, of mean 1, that make every bin ``b`` count the same, up to ``cap``."""
    count = np.bincount(b)
    weights = np.minimum(cap, count.max() / count[b])
    return weights / weights.mean()


def _flat_in_z(zs):
    # Fixed bins, the last open from z = 1.72. With frostz.training_weights they
    # start at the lowest redshift of the sample and go on to the highest, which
    # in simulations shifted B_LN and made the redshifts above z = 1.5 worse.
    b = (np.log1p(zs) / 0.05).astype(int)
    return _counts_flat(np.clip(b, 0, int(np.log1p(1.8) / 0.05)), 10.0)


def flat_weights(zs, mag):
    """Weights flat in ``ln(1 + z)`` and in r."""
    b = ((np.clip(mag, *MAG_RANGE) - MAG_RANGE[0]) / 0.5).astype(int)
    weights = _flat_in_z(zs) * _counts_flat(np.minimum(b, 18), 20.0)
    return weights / weights.mean()


def lensing_r_weights(zs, mag_spec, mag_shear, w_shear):
    """Reweight spectra to the shear-weighted r-magnitude distribution."""
    weights = _flat_in_z(zs)
    edges = np.arange(MAG_RANGE[0], MAG_RANGE[1] + 0.01, 0.25)
    good = np.isfinite(mag_shear) & (w_shear > 0)
    want = np.histogram(
        np.clip(mag_shear[good], *MAG_RANGE), edges, weights=w_shear[good]
    )[0] / w_shear[good].sum()
    b = np.digitize(np.clip(mag_spec, *MAG_RANGE), edges) - 1
    b = np.minimum(b, len(edges) - 2)
    have = np.bincount(b, weights, len(edges) - 1) / weights.sum()
    weights = weights * want[b] / np.maximum(have[b], 1e-6)
    weights = np.minimum(weights / weights.mean(), 25.0)
    return weights / weights.mean()


def train(
    bank,
    filters,
    z_grid,
    phot,
    zs,
    deep,
    *,
    mode="ak",
    tau=0.12,
    prior_mix=0.5,
    corrected_moments=True,
    joint=None,
    weights=None,
    joint_weights=None,
    epochs=None,
    seed=0,
):
    """Train ``bank`` and tabulate it, with its spectral moments.

    Parameters
    ----------
    bank, filters : frostz.TemplateBank, frostz.FilterBank
        The starting point, and the filters in ``BANDS`` order.
    z_grid : numpy.ndarray
        Redshift nodes of the training and of the weights.
    phot : Photometry
        Of the galaxies with spectra.
    zs : numpy.ndarray
        Their spectroscopic redshifts.
    deep : numpy.ndarray of bool
        Those in the deep fields, which the first prior is learnt from. The
        second is learnt from all.
    mode : {'zp_err', 'a0', 'ag', 'ak'}
        Last template correction to free.
    tau : float
        Size of the per-template corrections.
    prior_mix : float
        Weight of the second prior.
    corrected_moments : bool
        Whether the moments are those of the corrected templates.
    joint : Photometry, optional
        A second measurement of the same galaxies, for the likelihood only.
    weights, joint_weights : numpy.ndarray, optional
        Weights in the likelihood; by default flat in redshift and magnitude.
    epochs : tuple of int, optional
        Epochs of the stages that free the error terms, the shared correction,
        the other corrections, the deep prior and the full prior. By default
        fewer for large samples.
    seed : int

    Returns
    -------
    frostz.ModelGrid

    """
    zs = np.clip(zs, z_grid[0], z_grid[-1])
    phot = replace(phot, mag=np.clip(phot.mag, *MAG_RANGE))
    if weights is None:
        weights = flat_weights(zs, phot.mag)
    sample, z_lik = phot, zs
    if joint is not None:
        joint = replace(joint, mag=np.clip(joint.mag, *MAG_RANGE))
        if joint_weights is None:
            joint_weights = flat_weights(zs, joint.mag)
        sample, z_lik = phot + joint, np.concatenate([zs, zs])
        weights = np.concatenate([weights, joint_weights])

    big = len(z_lik) > 40_000
    if epochs is None:
        epochs = (6, 8, 12, 45, 10) if big else (25, 30, 35, 45, 35)
    config = replace(BASE, batch_size=512 if big else 256, seed=seed)
    response = filters.response_tensor(bank.wave_um, z_grid, igm=True)

    def learn(bank, galaxies, z, config, **kwargs):
        return frostz.train_bank(
            bank, filters, galaxies.flux, galaxies.err**2, z,
            ok=galaxies.ok & (galaxies.err > 0), z_grid=z_grid,
            response=response, config=config, **kwargs,
        )[0]

    stages = [dict(corrections="none", epochs=epochs[0])]
    if mode != "zp_err":
        stages.append(dict(corrections="shared", epochs=epochs[1]))
    lr = dict(lr=5e-3, lr_weights=15e-3) if big else {}
    if mode == "ag":
        stages.append(dict(corrections="group", epochs=epochs[2],
                           tau_a=0.5, tau_smooth=0.15, **lr))
    if mode == "ak":
        stages.append(dict(corrections="template", epochs=epochs[2],
                           tau_a=tau, **lr))
    for stage in stages:
        bank = learn(bank, sample, z_lik, replace(config, **stage), weights=weights)

    def prior(rows, **settings):
        """Learn a prior from ``rows``, everything else held as it is."""
        fixed = replace(config, epochs=0, corrections="none", **settings)
        return learn(bank, phot[rows], zs[rows], fixed, mag=phot.mag[rows],
                     weights=np.ones(len(zs[rows]))).prior

    priors = [
        prior(np.flatnonzero(deep), prior_epochs=epochs[3], seed=seed + 10,
              batch_size=min(128, max(32, int(np.sum(deep)) // 2))),
        prior(np.arange(len(zs)), prior_epochs=epochs[4], seed=seed + 20),
    ]
    bank = replace(bank, prior=frostz.MagnitudePrior.mixture(
        priors, [1 - prior_mix, prior_mix]))

    f_nu = bank.corrected_templates() if corrected_moments else bank.base_templates
    b_ln, v_dcr = r_band_moments(bank.wave_um, f_nu, z_grid)
    return bank.grid(
        filters,
        z_grid,
        response=response,
        averages=dict(
            b_ln=b_ln,
            v_dcr=v_dcr,
            b_ln_hsc_g=hsc_band_moment(
                bank.wave_um,
                f_nu,
                z_grid,
                response[:, BANDS.index("g")],
                LAM_REF_HSC_G_NM,
            ),
            b_ln_hsc_z=hsc_band_moment(
                bank.wave_um,
                f_nu,
                z_grid,
                response[:, BANDS.index("z")],
                LAM_REF_HSC_Z_NM,
            ),
        ),
    )


def _extract_columns(df, flux_prefix, err_prefix, flux_suffix):
    def stack(prefix):
        return np.column_stack([
            df[f"{prefix}_{b}{flux_suffix}"].values
            if f"{prefix}_{b}{flux_suffix}" in df.columns
            else np.full(len(df), np.nan)
            for b in BANDS
        ]).astype(np.float64)

    flux, err = stack(flux_prefix), stack(err_prefix)
    ok = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if flux_prefix == "FLUX_SW" and "OK_r" in df.columns:
        ok &= np.column_stack([
            df[f"OK_{b}"].values.astype(bool)
            if f"OK_{b}" in df.columns
            else np.ones(len(df), dtype=bool)
            for b in BANDS
        ])
    if flux_prefix == "FLUX_SW" and "FLUX_GAAP_r" in df.columns:
        fg = df["FLUX_GAAP_r"].values.astype(np.float64)
        fr = np.where(ok[:, 2] & np.isfinite(fg) & (fg > 0), fg, flux[:, 2])
    else:
        fr = flux[:, 2]
    mag = 23.9 - 2.5 * np.log10(
        np.maximum(np.where(np.isfinite(fr) & (fr > 0), fr, 1e-9), 1e-9)
    )
    return Photometry(flux, err, ok, mag)


def train_from_table(
    cache,
    spectra_path,
    out_path,
    flux_prefix="FLUX_AP",
    err_prefix="FLUXERR_AP",
    flux_suffix="_NOSHEAR",
    unlabeled_path=None,
    joint_fluxes=False,
    **settings,
):
    """Train frostz from matched photometry and spectra; return size and md5.

    When ``unlabeled_path`` is supplied, the likelihood is weighted to match
    the shear-sample r-magnitude distribution while the two-bank redshift
    prior remains purely spectroscopic (50% deep fields, 50% all spectra).
    ``settings`` are those of :func:`train`.
    """
    import pyarrow.parquet as pq

    columns = (flux_prefix, err_prefix, flux_suffix)
    df = pq.read_table(spectra_path).to_pandas()
    for col in ("in_shear_cut", "in_shear"):
        if col in df.columns:
            df = df[df[col].astype(bool)].reset_index(drop=True)
            break
    phot = _extract_columns(df, *columns)
    zs = df["zs"].values.astype(np.float64)
    deep = df["has_deep" if "has_deep" in df.columns else "deep"].values
    if joint_fluxes and "FLUX_SW_r" in df.columns:
        settings["joint"] = _extract_columns(df, "FLUX_SW", "FLUXERR_SW", "")

    if unlabeled_path is not None:
        udf = pq.read_table(unlabeled_path).to_pandas()
        target = (
            _extract_columns(udf, *columns).mag,
            udf["shear_w"].values.astype(np.float64)
            if "shear_w" in udf.columns
            else np.ones(len(udf)),
        )
        settings["weights"] = lensing_r_weights(zs, phot.mag, *target)
        if "joint" in settings:
            settings["joint_weights"] = lensing_r_weights(
                zs, settings["joint"].mag, *target)

    model = train(*starting_point(cache), redshift_grid(), phot, zs,
                  deep.astype(bool), **settings)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    model.save(out_path)
    raw = out_path.read_bytes()
    return len(raw), hashlib.md5(raw).hexdigest()


def main(argv: list[str] | None = None) -> None:
    """CLI entry point for training frostz weights."""
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_get = sub.add_parser(
        "download", help="Fetch public SVO filters and EAZY FSPS SEDs")
    p_get.add_argument("--cache", type=Path, required=True)

    p_tr = sub.add_parser(
        "train",
        help="Train frostz weights on own photometry and public spectra",
    )
    p_tr.add_argument("--cache", type=Path, required=True,
                      help="Directory of the downloaded templates and filters")
    p_tr.add_argument("--spectra", type=Path, required=True,
                      help="Parquet table of galaxies with spectra; columns: --help of the module")
    p_tr.add_argument("--out", type=Path, required=True,
                      help="Weights to write")
    p_tr.add_argument("--unlabeled", type=Path, default=None,
                      help="Parquet table of the shear sample to match in r")
    p_tr.add_argument("--joint-fluxes", action="store_true",
                      help="Train the likelihood on the FLUX_SW columns as well")
    p_tr.add_argument("--flux-prefix", default="FLUX_AP")
    p_tr.add_argument("--err-prefix", default="FLUXERR_AP")
    p_tr.add_argument("--flux-suffix", default="_NOSHEAR")
    p_tr.add_argument("--mode", choices=MODES, default="ak",
                      help="Last correction to free: none, one shared by all"
                      " templates, one per colour group, or one per template")
    p_tr.add_argument("--tau", type=float, default=0.12,
                      help="Size of the per-template corrections")
    p_tr.add_argument("--prior-mix", type=float, default=0.5,
                      help="Weight of the prior from all spectra")
    p_tr.add_argument(
        "--raw-moments",
        action="store_true",
        help="Compute r-band moments on uncorrected SEDs",
    )
    p_tr.add_argument("--seed", type=int, default=0)

    args = ap.parse_args(argv)
    t0 = time.time()
    if args.cmd == "download":
        starting_point(args.cache)
        print(f"filled {args.cache} in {time.time() - t0:.1f}s")
    else:
        size, md5 = train_from_table(
            args.cache,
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
            joint_fluxes=args.joint_fluxes,
            seed=args.seed,
        )
        print(
            f"wrote {args.out}: {size} bytes, md5={md5} "
            f"({time.time() - t0:.1f}s)"
        )


if __name__ == "__main__":
    main()
