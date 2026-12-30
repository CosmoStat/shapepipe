r"""What the pixel PSF's first stage passes on from star to star.

The pixel PSF fitted without PSFEx has two stages. The error of its second
stage is read from pairs of stars left out by algebra on the ``STAR_FIT`` table
(``star_fit.pair_out_residuals``), with the first stage left as it is. The first
stage saw both stars too, so that algebra reads the PSF error low. This command
measures by how much, with refits: every sky object gets one of ten folds, each
exposure is refitted ten times without one fold, and for pairs of stars in one
fold it compares

- the refit, in which both stars left both stages, with
- the algebra, in which the whole fold left the second stage only.

The difference is to be added to the rho statistics of pairs left out. It is a
property of the PSF model: measure it once per version, on about 80 exposures.

    python -m shapepipe.modules.jax_psf_package.first_stage \
        --prior stack5 --out DIR [--part K/N] EXPOSURE...

An EXPOSURE is a tar or a directory of ``star_split_ratio_*`` star catalogues.
Parts can run at the same time; the one that finds every exposure done writes
``DIR/first_stage.npz`` and prints it. Star colors are not used. Stars that are not
certainly single have no fold: they stay in every fit and are not tested.
"""

import argparse
import os
from pathlib import Path

import jax.numpy as jnp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from shapepipe.modules.jax_psf_package.data import load_exposure
from shapepipe.modules.jax_psf_package.pipeline import default_nonaffine_config
from shapepipe.modules.jax_psf_package.render import (
    STAR_BUCKETS,
    jax_adaptive_moments,
    next_bucket,
)
from shapepipe.modules.jax_psf_package.pixel_field import (
    fit_rung2_nonaffine_exposure,
)
from shapepipe.modules.psfex_reg_package import star_field, star_fit

CONFIGS = {
    "stack5": default_nonaffine_config,
}
N_FOLDS = 10
ARCMIN = np.pi / 180 / 60
EDGES = np.array([0.3, 1.0, 2.5, 5.0, 10.0, 20.0])  # separation [arcmin]
RHO = ("rho_1", "rho_2", "rho_3", "rho_4", "rho_5")


def unit(ra, dec):
    """Unit vectors of sky positions in degrees."""
    ra, dec = np.radians(ra), np.radians(dec)
    return np.column_stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
    )


def sky_folds(positions, n_folds=N_FOLDS, match=1.5, seed=2026):
    """Fold of every star of every exposure; one sky object has one fold.

    ``positions`` holds (ra, dec) [deg] per exposure, ``match`` is in arcsec.
    """
    n = [len(ra) for ra, _ in positions]
    x = np.concatenate([unit(ra, dec) for ra, dec in positions])
    pairs = cKDTree(x).query_pairs(match / 60 * ARCMIN, output_type="ndarray")
    links = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(x), len(x)))
    n_obj, obj = connected_components(links, directed=False)
    fold = np.random.default_rng(seed).integers(0, n_folds, n_obj)[obj]
    return np.split(fold, np.cumsum(n)[:-1])


def model_moments(stamps):
    """(g1, g2, ln T) of model stamps."""
    n = len(stamps)
    padded = np.concatenate(
        [stamps, np.repeat(stamps[:1], next_bucket(n, STAR_BUCKETS) - n, 0)]
    )
    g1, g2, T = (
        np.asarray(m)[:n] for m in jax_adaptive_moments(jnp.asarray(padded))
    )
    return np.column_stack([g1, g2, np.log(T)])


def fold_out_of_second_stage(P, u, N, members):
    """Move of the model at the stars ``members`` when they all leave the second stage."""
    move = np.empty((len(members), len(P)))
    for c, (P_c, u_c, N_c) in enumerate(zip(P, u, N)):
        left_out = np.linalg.solve(P_c[np.ix_(members, members)], u_c[members])
        move[:, c] = N_c[members] * u_c[members] - left_out
    return move


def refit_exposure(exp, cfg, fold):
    """Residuals (g1, g2, ln T) of every star without its fold: by refit, and by algebra.

    Returns the stars' own moments, the two sets of residuals, and the stars
    that can be used.
    """
    exp.acc = np.ones(exp.n_stars, bool)
    fold = np.where(exp.single, fold, -1)
    star = star_field.moments(exp.vignets.astype(float), ~exp.masks)
    star[:, 2] = np.log(star[:, 2])

    exp.reserve = np.zeros(exp.n_stars, bool)
    fit = fit_rung2_nonaffine_exposure(exp, cfg)
    in_fit = fit["train_idx"]
    algebra = star - model_moments(fit["pred_native_fp"])
    P, u = star_fit.rebuild_exposure_precision(*fit["star_fit"])
    N = np.stack([fit["star_fit"][0][k] for k in ("N_G1", "N_G2", "N_T")])
    for k in np.unique(fold[in_fit][exp.single[in_fit]]):
        members = np.flatnonzero(fold[in_fit] == k)
        algebra[in_fit[members]] -= fold_out_of_second_stage(P, u, N, members)

    refit = np.full_like(star, np.nan)
    for k in np.unique(fold[exp.single]):
        exp.reserve = fold == k
        pred = fit_rung2_nonaffine_exposure(exp, cfg)["pred_native_fp"]
        refit[exp.reserve] = star[exp.reserve] - model_moments(
            pred[exp.reserve]
        )

    use = np.zeros(exp.n_stars, bool)
    use[in_fit] = True
    use &= np.isfinite(refit).all(1) & np.isfinite(algebra).all(1)
    off = np.abs(refit - np.median(refit[use], axis=0))
    use &= (off < (0.08, 0.08, 0.3)).all(1)
    return star, refit, algebra, use


def products(star, residual, i, j):
    """The five rho products of the pairs (i, j), rows as in ``RHO``."""
    e = residual[:, :2]
    p = star[:, :2] - e
    w = star[:, :2] * residual[:, 2:]

    def dot(a, b):
        return 0.5 * ((a[i] * b[j]).sum(1) + (b[i] * a[j]).sum(1))

    return np.stack([dot(e, e), dot(p, e), dot(w, w), dot(e, w), dot(p, w)])


def combine(files):
    """Rho statistics of same-fold pairs by refit and by algebra, from the saved exposures.

    Returns a dict: ``refit``, ``algebra`` and ``difference`` with their errors,
    each (one exposure | different exposures, rho, separation). Errors leave out
    one exposure at a time.
    """
    cat = [dict(np.load(f)) for f in files]
    exposure = np.repeat(np.arange(len(cat)), [len(c["fold"]) for c in cat])
    cat = {k: np.concatenate([c[k] for c in cat]) for k in cat[0]}
    x = unit(cat["ra"], cat["dec"])
    n_exp, n_bin = len(files), len(EDGES) - 1
    # [refit | algebra | weight, one | different exposures, rho, separation], and
    # the part of it that goes when an exposure is left out
    total = np.zeros((3, 2, len(RHO), n_bin))
    gone = np.zeros((n_exp, *total.shape))
    for k in np.unique(cat["fold"]):
        m = np.flatnonzero(cat["fold"] == k)
        pairs = cKDTree(x[m]).query_pairs(
            EDGES[-1] * ARCMIN, output_type="ndarray"
        )
        i, j = m[pairs].T
        r = np.linalg.norm(x[i] - x[j], axis=1) / ARCMIN
        i, j, b = (v[r >= EDGES[0]] for v in (i, j, np.digitize(r, EDGES) - 1))
        weight = cat["weight"][i] * cat["weight"][j]
        values = [
            products(cat["star"], cat[name], i, j)
            for name in ("refit", "algebra")
        ] + [np.ones((len(RHO), len(i)))]
        two = exposure[i] != exposure[j]
        for q, value in enumerate(values):
            for s, v in enumerate(weight * value):
                total[q, :, s] += np.bincount(
                    two * n_bin + b, v, 2 * n_bin
                ).reshape(2, -1)
                for end, counts in ((i, np.ones_like(two)), (j, two)):
                    index = (exposure[end] * 2 + two) * n_bin + b
                    gone[:, q, :, s] += np.bincount(
                        index, counts * v, 2 * n_exp * n_bin
                    ).reshape(n_exp, 2, n_bin)

    def ratio(a):
        return np.divide(
            a[:2], a[2], out=np.full_like(a[:2], np.nan), where=a[2] > 0
        )

    value = ratio(total)
    drop = np.stack([ratio(total - g) for g in gone])

    def error(d):
        return np.sqrt((n_exp - 1) / n_exp * ((d - d.mean(0)) ** 2).sum(0))

    return dict(
        refit=value[0],
        refit_err=error(drop[:, 0]),
        algebra=value[1],
        algebra_err=error(drop[:, 1]),
        difference=value[0] - value[1],
        difference_err=error(drop[:, 0] - drop[:, 1]),
        edges=EDGES,
        rho=np.array(RHO),
        n_exposures=n_exp,
    )


def show(result):
    """Print the result of ``combine``."""
    where = ("both stars in one exposure", "stars in different exposures")
    head = "".join(f"{a:g}-{b:g}'".rjust(18) for a, b in zip(EDGES, EDGES[1:]))
    print(f"{int(result['n_exposures'])} exposures; rho_plus in 1e-6")
    for s, name in enumerate(where):
        if np.isnan(result["refit"][s]).all():
            continue
        print(f"\n{name}\n{'':20s}{head}")
        for r, rho in enumerate(RHO):
            for what in ("refit", "algebra", "difference"):
                v, e = (1e6 * result[k][s, r] for k in (what, what + "_err"))
                row = "".join(f"{a:9.3f} +-{b:6.3f}" for a, b in zip(v, e))
                print(f"{rho} {what:14s}{row}")


def main(argv=None):
    """Refit the exposures of one part; combine once all are there."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("exposures", nargs="+")
    parser.add_argument("--prior", choices=CONFIGS, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--part", default="0/1", help="K/N: every N-th exposure from K"
    )
    args = parser.parse_args(argv)
    part, n_parts = map(int, args.part.split("/"))
    args.out.mkdir(parents=True, exist_ok=True)

    paths = sorted(args.exposures, key=lambda p: Path(p).stem)
    files = [args.out / f"{Path(p).stem}.npz" for p in paths]
    todo = [
        k for k in range(part, len(paths), n_parts) if not files[k].exists()
    ]
    if todo:
        positions = []
        for path in paths:
            exp = load_exposure(path)
            positions.append((exp.ra, exp.dec))
        folds = sky_folds(positions)
    for k in todo:
        exp = load_exposure(paths[k])
        star, refit, algebra, use = refit_exposure(
            exp, CONFIGS[args.prior](), folds[k]
        )
        variance = 0.0022**2 + (0.985 / exp.snr) ** 2 + 0.0015**2
        partial = args.out / f"tmp-{files[k].name}"
        np.savez(
            partial,
            star=(star - np.median(star[use], axis=0))[use],
            refit=refit[use],
            algebra=algebra[use],
            fold=folds[k][use],
            weight=1e-5 / variance[use],
            ra=exp.ra[use],
            dec=exp.dec[use],
        )
        os.replace(partial, files[k])
        print(f"{files[k].stem}: {use.sum()} of {len(use)} stars", flush=True)

    if all(f.exists() for f in files):
        result = combine(files)
        np.savez(args.out / "first_stage.npz", prior=args.prior, **result)
        show(result)


if __name__ == "__main__":
    main()
