"""Device rate of the jax ngmix backend on synthetic multi-epoch objects.

Builds N objects (51x51 stamps, 2-6 epochs, S/N ~ 20-200) on the CPU once,
then times :class:`~shapepipe.modules.ngmix_package.jax_backend.JaxEngine`
on them after a compile pass, and prints the device, the rate in galaxies per
second and the peak device memory. A portability check for a new GPU: run it
in a short GPU job beside ``tests/module/test_ngmix_jax_backend.py``.

Usage: python ngmix_jax_bench.py [N_OBJ] [BATCH]
"""

import sys
import time

import jax
import numpy as np

from shapepipe.modules.ngmix_package.batches import obs_arrays
from shapepipe.modules.ngmix_package.jax_backend import JaxEngine
from shapepipe.modules.ngmix_package.ngmix import (
    Postage_stamp,
    build_observations,
    get_prior,
    stamp_pixel_scale,
)
from shapepipe.testing.simulate import make_data


def make_object(seed):
    rng = np.random.RandomState(seed)
    n_epochs = rng.randint(2, 7)
    gals, psfs, _, weights, flags, jacobs = make_data(
        rng=rng, shear=(0.02, 0.0), noise=10 ** rng.uniform(-5, -4),
        n_epochs=n_epochs, img_size=51, gal_hlr=rng.uniform(0.3, 0.8),
    )
    stamp = Postage_stamp(bkg_sub=False)
    stamp.gals, stamp.psfs, stamp.weights, stamp.flags, stamp.jacobs = (
        gals, psfs, weights, flags, jacobs,
    )
    stamp.epoch_names = [f"200000{k}-{k + 3}" for k in range(n_epochs)]
    obs = build_observations(stamp, rng, centroid_source="hsm")
    prior = get_prior(stamp_pixel_scale(stamp.jacobs), rng)
    return obs_arrays(obs), prior.cen_prior.sigma1


def main():
    n_obj = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
    batch = int(sys.argv[2]) if len(sys.argv) > 2 else 512
    print("device:", jax.devices()[0].device_kind, flush=True)
    objs, cen = zip(*(make_object(s) for s in range(n_obj)))
    engine = JaxEngine(metacal_noise="fusion", batch_size=batch)
    t0 = time.time()
    engine.run(objs, cen)
    print(f"compile + first pass: {time.time() - t0:.1f} s", flush=True)
    t0 = time.time()
    res = engine.run(objs, cen)
    dt = time.time() - t0
    n_ok = sum(r["resdict"]["noshear"]["flags"] == 0 for r in res)
    stats = jax.devices()[0].memory_stats() or {}
    print(f"{n_obj} objects in {dt:.1f} s: {n_obj / dt:.0f} gal/s"
          f" (batch {batch}, {n_ok} noshear fits unflagged),"
          f" peak device memory {stats.get('peak_bytes_in_use', 0) / 2**30:.1f}"
          " GiB")


if __name__ == "__main__":
    main()
