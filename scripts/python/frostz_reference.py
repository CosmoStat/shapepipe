"""Generate the frozen-weights parity fixture ``tests/fixtures/frostz_reference.npz``.

Draws 512 synthetic galaxies covering 5/6-band, partial-band (including u+r),
faint low-S/N, bright high-S/N, and invalid edge-case rows from the public
``frostz_bundle-v3-own.npz`` templates, evaluates them with the float64
``numpy`` backend, and saves the inputs and reference outputs.

Usage::

    python scripts/python/frostz_reference.py \\
        --bundle /path/to/frostz_bundle-v3-own.npz \\
        --out tests/fixtures/frostz_reference.npz
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from shapepipe.modules.frostz_package.frostz import (
    BANDS,
    MOMENTS,
    SUMMARIES,
    FrostzBundle,
)


def make_synthetic_galaxies(bundle_path: Path, seed: int = 20261230) -> dict[str, np.ndarray]:
    """Build 512 deterministic synthetic galaxies spanning UNIONS observing regimes."""
    rng = np.random.default_rng(seed)
    with np.load(bundle_path) as data:
        model_flux = np.asarray(data["flux"], dtype=np.float64)  # (nz, nt, 6)
    nz, nt, nb = model_flux.shape
    assert nb == len(BANDS)

    n = 512
    iz = rng.integers(2, min(165, nz - 5), size=n)
    ik = rng.integers(0, nt, size=n)
    base = model_flux[iz, ik, :]

    # Normalize to realistic uJy fluxes (r magnitude in [17, 26.5]).
    mag = np.empty(n, dtype=np.float64)
    snr = np.empty(n, dtype=np.float64)
    # 0..255: 5/6-band ordinary galaxies
    mag[:256] = rng.uniform(19.0, 24.5, 256)
    snr[:256] = 10.0 ** rng.uniform(0.3, 2.0, 256)
    # 256..383: partial-band galaxies
    mag[256:384] = rng.uniform(19.5, 24.5, 128)
    snr[256:384] = 10.0 ** rng.uniform(0.5, 1.8, 128)
    # 384..447: faint low-S/N galaxies
    mag[384:448] = rng.uniform(24.0, 26.5, 64)
    snr[384:448] = rng.uniform(1.0, 5.0, 64)
    # 448..479: bright high-S/N galaxies
    mag[448:480] = rng.uniform(17.0, 20.0, 32)
    snr[448:480] = rng.uniform(50.0, 300.0, 32)
    # 480..511: edge-case rows
    mag[480:] = rng.uniform(20.0, 24.0, 32)
    snr[480:] = rng.uniform(5.0, 30.0, 32)

    r_flux = 10.0 ** ((23.9 - mag) / 2.5)
    true_flux = base * (r_flux / np.maximum(base[:, 2], 1e-12))[:, None]
    band_noise = np.array([1.5, 0.8, 1.0, 1.2, 2.0, 2.5])
    err = (r_flux / snr)[:, None] * band_noise[None, :]
    flux = true_flux + rng.normal(0.0, err)
    ok = np.ones((n, nb), dtype=bool)

    # 0..127: 5-band (no z2); 128..255: all 6 bands
    ok[:128, 5] = False
    # 256..287: {u, r} only
    ok[256:288, :] = False
    ok[256:288, [0, 2]] = True
    # 288..319: {r, i} only
    ok[288:320, :] = False
    ok[288:320, [2, 3]] = True
    # 320..351: {u, g, r} only
    ok[320:352, :] = False
    ok[320:352, [0, 1, 2]] = True
    # 352..383: {g, r, i, z}
    ok[352:384, :] = False
    ok[352:384, [1, 2, 3, 4]] = True

    # 480..487: r-only (single band -> unfitted)
    ok[480:488, :] = False
    ok[480:488, 2] = True
    # 488..495: zero bands -> unfitted
    ok[488:496, :] = False
    # 496..503: NaN flux or zero error in one band (still >= 4 valid bands)
    flux[496:500, 0] = np.nan
    err[500:504, 1] = 0.0
    # 504..511: NaN mag -> unfitted
    mag[504:512] = np.nan

    return dict(
        flux=flux.astype(np.float32),
        err=err.astype(np.float32),
        ok=ok,
        mag=mag.astype(np.float32),
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bundle", type=Path, required=True)
    ap.add_argument(
        "--out",
        type=Path,
        default=Path("tests/fixtures/frostz_reference.npz"),
    )
    args = ap.parse_args()

    galaxies = make_synthetic_galaxies(args.bundle)
    bundle = FrostzBundle(args.bundle)
    ref = bundle.fit(
        galaxies["flux"],
        galaxies["err"],
        galaxies["ok"],
        galaxies["mag"],
        seed=0,
        backend="numpy",
    )
    cols = (*SUMMARIES, *MOMENTS, "NBAND", "CHROM_VALID")
    payload = {**galaxies, **{f"ref_{c}": ref[c] for c in cols}}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, **payload)
    print(f"wrote {args.out} ({args.out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
