"""BUILD THE FROSTZ BUNDLE.

Turns a trained frostz directory (template library, filters and two parameter
banks) into the single ``.npz`` file the pipeline reads: model fluxes, and the
r-band moments ``b_ln`` and ``V_DCR``, of every template at every redshift.

Run once per set of trained weights::

    python -m shapepipe.modules.frostz_package.bundle FROSTZ_ROOT OUT.npz

The likelihood comes from ``BANK``. The prior is the equal mixture of the
priors of ``BANK`` and ``PRIOR_BANK``, frostz's production setting.
"""

import sys
from pathlib import Path

import numpy as np

from shapepipe.modules.frostz_package.frostz import BANDS
from shapepipe.modules.jax_psf_package.chromatic import (
    spectral_moments_from_sed,
)

BANK = "p3_deep_akl"
PRIOR_BANK = "p2_sup_akm"
PRIOR_MIX = 0.5
N_GROUPS = 6

FILTERS = {
    "u": "CFHT_MegaCam.u",
    "g": "Subaru_HSC.g",
    "r": "CFHT_MegaCam.r",
    "i": "PAN-STARRS_PS1.i",
    "z": "Subaru_HSC.z",
    "z2": "PAN-STARRS_PS1.z",
}
LAM_MAX_REST_UM = 1.2
KNOT_STEP = 0.05
PRIOR_KEYS = ("lnw", "pc", "pd", "pal", "pz0", "pzk", "pdb")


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


def raw_templates(root):
    """Return the rest wavelength [um], physical ``F_nu`` and colour group."""
    flux = np.load(root / "data" / "library_lib1000uv_flux.npy")
    wave = np.load(root / "data" / "library_lib1000uv_meta.npz")["wave_um"]
    wave = wave.astype(float)
    keep = wave <= LAM_MAX_REST_UM
    wave, flux = wave[keep], flux[:, keep].astype(float)
    optical = (wave > 0.4) & (wave < 1.0)
    ref = np.median(flux[:, optical], axis=1, keepdims=True)
    flux = np.maximum(flux / np.maximum(ref, 1e-30), 1e-8)

    # Groups rank the templates from blue to red.
    near_uv = flux[:, (wave > 0.33) & (wave < 0.39)].mean(1)
    red = flux[:, (wave > 0.56) & (wave < 0.68)].mean(1)
    rank = np.argsort(np.argsort(-2.5 * np.log10(near_uv / red)))
    group = rank * N_GROUPS // len(flux)
    return wave, flux, group


def corrected_templates(root, params):
    """Return the rest wavelength [um], spline-corrected ``F_nu`` and group.

    The spline correction is trained jointly with per-band zero-point shifts
    ``exp(g)`` for broad-band photo-z likelihoods. Use ``raw_templates`` for
    in-band chromatic moments so the broad-band ``(a, g)`` tilt degeneracy
    does not bias ``b_ln``.
    """
    wave, flux, group = raw_templates(root)
    # The correction is linear in ln(wavelength) between knots.
    knots = np.arange(
        np.log(0.0912), np.log(LAM_MAX_REST_UM) + KNOT_STEP, KNOT_STEP
    )
    nodes = params["a"] + params["a0"]
    corr = np.array([np.interp(np.log(wave), knots, row) for row in nodes])
    return wave, flux * np.exp(corr), group


def band_fluxes(root, wave, f_nu, z_grid, zero_points):
    """Return photon-weighted band fluxes ``[nz, n_template, n_band]``."""
    dln = np.log(wave[1] / wave[0])
    out = np.empty((len(z_grid), len(f_nu), len(BANDS)), np.float32)
    for ib, band in enumerate(BANDS):
        table = np.loadtxt(root / "filters" / f"{FILTERS[band]}.dat")
        lam, trans = table[:, 0] / 1e4, np.clip(table[:, 1], 0, None)
        norm = np.trapezoid(trans / lam, lam)
        for iz, z in enumerate(z_grid):
            lam_obs = wave * (1 + z)
            resp = np.interp(lam_obs, lam, trans, left=0.0, right=0.0)
            resp = resp * igm_transmission(lam_obs, z) * dln / norm
            out[iz, :, ib] = f_nu @ resp * zero_points[ib]
    return out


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


def build(root, out_path):
    """Build the bundle from a frostz directory and write it."""
    root = Path(root)
    bank = dict(np.load(root / "bank" / BANK / "params.npz"))
    other = dict(np.load(root / "bank" / PRIOR_BANK / "params.npz"))
    z_grid = redshift_grid()
    wave, f_nu_raw, group = raw_templates(root)
    _, f_nu_corr, _ = corrected_templates(root, bank)
    b_ln, v_dcr = r_band_moments(wave, f_nu_raw, z_grid)
    np.savez_compressed(
        out_path,
        bands=np.array(BANDS),
        bank=np.array([BANK, PRIOR_BANK]),
        prior_mix=PRIOR_MIX,
        z_grid=z_grid,
        group=group,
        flux=band_fluxes(root, wave, f_nu_corr, z_grid, np.exp(bank["g"])),
        b_ln=b_ln,
        v_dcr=v_dcr,
        err_scale=np.exp(bank["lnalpha"]),
        err_floor=np.exp(bank["lnsig"]),
        **{
            f"prior{i}_{key}": params[key]
            for i, params in enumerate((bank, other))
            for key in PRIOR_KEYS
        },
    )


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2])
