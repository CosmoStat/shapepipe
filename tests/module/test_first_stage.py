"""The ten-fold measurement of what the pixel PSF's first stage passes between stars."""

import numpy as np
import pytest

from shapepipe.modules.jax_psf_package import first_stage as fs

ARCSEC = 1 / 3600


def test_one_sky_object_has_one_fold():
    rng = np.random.default_rng(1)
    ra, dec = rng.uniform(200, 201, 400), rng.uniform(40, 41, 400)
    seen = rng.permutation(400)[:300]
    moved = (
        ra[seen] + rng.normal(0, 0.1, 300) * ARCSEC,
        dec[seen] + rng.normal(0, 0.1, 300) * ARCSEC,
    )
    first, second = fs.sky_folds([(ra, dec), moved])
    assert np.array_equal(first[seen], second)
    assert set(first) == set(range(fs.N_FOLDS))


def test_fold_out_of_second_stage_equals_a_refit():
    """The move of a Gaussian-process fit at stars that all leave it."""
    rng = np.random.default_rng(2)
    n, x = 60, rng.uniform(0, 1, 60)
    K = np.exp(-np.abs(x[:, None] - x[None]) / 0.3)
    N = rng.uniform(0.2, 2, (3, n))
    y = rng.normal(size=(3, n))
    P = np.stack([np.linalg.inv(K + np.diag(v)) for v in N])
    u = np.einsum("cij,cj->ci", P, y)
    out = np.arange(0, n, 7)
    kept = np.setdiff1d(np.arange(n), out)
    for c, move in enumerate(fs.fold_out_of_second_stage(P, u, N, out).T):
        every = K[out] @ u[c]
        C = K[np.ix_(kept, kept)] + np.diag(N[c][kept])
        refit = K[np.ix_(out, kept)] @ np.linalg.solve(C, y[c][kept])
        np.testing.assert_allclose(move, refit - every, atol=1e-10)


@pytest.fixture
def saved(tmp_path):
    """Four saved exposures, of which the first three show the same stars."""
    rng = np.random.default_rng(3)
    sky = rng.uniform(0, 0.4, (2, 150)) + [[200.0], [0.0]]
    files = []
    for k, shift in enumerate((0.0, 0.0, 0.0, 5.0)):
        n = 150
        files.append(tmp_path / f"{k}.npz")
        np.savez(
            files[-1],
            star=rng.normal(0, 0.03, (n, 3)),
            refit=rng.normal(0, 0.01, (n, 3)),
            algebra=rng.normal(0, 0.01, (n, 3)),
            fold=np.arange(n) % 5,
            weight=rng.uniform(0.5, 1, n),
            ra=sky[0] + shift,
            dec=sky[1],
        )
    return files


def test_combine_equals_a_sum_over_every_pair(saved):
    """Same-fold pairs only, split by exposure, and never a star with itself."""
    result = fs.combine(saved)
    cats = [dict(np.load(f)) for f in saved]
    star = [(k, i) for k in range(4) for i in range(150)]
    n_bin = len(fs.EDGES) - 1
    num = np.zeros((2, 2, n_bin))
    den = np.zeros((2, n_bin))
    for a, (k, i) in enumerate(star):
        for m, j in star[:a]:
            A, B = cats[k], cats[m]
            if A["fold"][i] != B["fold"][j]:
                continue
            step = (A["ra"][i] - B["ra"][j], A["dec"][i] - B["dec"][j])
            b = np.digitize(np.hypot(*step) * 60, fs.EDGES) - 1
            if not 0 <= b < n_bin:
                continue
            w = A["weight"][i] * B["weight"][j]
            e, f = A["refit"][i, :2], B["refit"][j, :2]
            p, q = A["star"][i, :2] - e, B["star"][j, :2] - f
            num[int(k != m), :, b] += w * np.array(
                [e @ f, 0.5 * (p @ f + q @ e)]
            )
            den[int(k != m), b] += w
    np.testing.assert_allclose(
        result["refit"][:, :2], num / den[:, None], rtol=1e-3, atol=1e-9
    )
    np.testing.assert_allclose(
        result["difference"], result["refit"] - result["algebra"], atol=1e-15
    )
    assert (result["difference_err"] > 0).all()


def test_error_leaves_out_whole_exposures(saved):
    """Leaving an exposure out equals never having had it, for both kinds of pairs."""
    values = np.stack(
        [
            fs.combine([f for f in saved if f != out])["difference"]
            for out in saved
        ]
    )
    n = len(saved)
    error = np.sqrt((n - 1) / n * ((values - values.mean(0)) ** 2).sum(0))
    np.testing.assert_allclose(
        fs.combine(saved)["difference_err"], error, rtol=1e-8
    )
