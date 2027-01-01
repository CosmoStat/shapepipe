"""Reliability tests for the batched ngmix GPU server."""

import types
import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp  # noqa: E402

from shapepipe.modules.ngmix_package import gpu_server  # noqa: E402


@pytest.mark.parametrize("on_dev", [True, False])
def test_gather_resident_batch_survives_disconnected_client(tmp_path, on_dev):
    """When one client disconnects and releases its resident handle while a
    shared batch is queued, surviving clients' rows still gather intact and
    dead rows are zero-weighted instead of dropping the whole batch."""
    srv = gpu_server.Server(
        str(tmp_path / "ngmix.sock"), str(tmp_path / "stats.json"), batch_size=8
    )
    n, n_e = 5, 2
    mims = np.arange(2 * 5 * n_e * n * n, dtype=np.float32).reshape(2, 5, n_e, n, n) + 1.0
    mwts = np.full((2, n_e, n, n), 2.5, dtype=np.float32)
    if on_dev:
        mims_ref = jnp.asarray(mims)
        mwts_ref = jnp.asarray(mwts)
    else:
        mims_ref = mims
        mwts_ref = mwts

    # Batch of 4 rows: rows 0, 2 belong to dead handle 1; rows 1, 3 belong to live handle 2.
    packed = {
        "hid": np.array([1, 2, 1, 2], dtype=np.int64),
        "obj_idx": np.array([0, 0, 0, 1], dtype=np.int32),
        "shear_type": np.array([0, 1, 2, 3], dtype=np.int32),
        "epoch_idx": np.array([[0, 1], [0, 1], [0, 1], [1, 0]], dtype=np.int32),
        "mask_bits": np.zeros((4, n_e, (n * n + 7) // 8), dtype=np.uint8),
    }
    res_refs = {
        1: None,  # disconnected client
        2: (mims_ref, mwts_ref, int(mims.nbytes + mwts.nbytes), on_dev),
    }

    images, weights = srv._gather_resident_batch(packed, res_refs, n)
    assert images is not None and weights is not None
    images_np = np.asarray(images)
    weights_np = np.asarray(weights)

    # Dead rows are zeroed cleanly.
    assert np.all(images_np[[0, 2]] == 0.0)
    assert np.all(weights_np[[0, 2]] == 0.0)

    # Surviving client's rows match its exact resident stamps and weights.
    np.testing.assert_allclose(images_np[1, 0], mims[0, 1, 0])
    np.testing.assert_allclose(images_np[1, 1], mims[0, 1, 1])
    np.testing.assert_allclose(images_np[3, 0], mims[1, 3, 1])
    np.testing.assert_allclose(images_np[3, 1], mims[1, 3, 0])
    np.testing.assert_allclose(weights_np[[1, 3]], 2.5)

    # If every client in the batch disconnected, dropping the batch returns (None, None).
    assert srv._gather_resident_batch(packed, {1: None, 2: None}, n) == (None, None)


def test_scatter_task_restarts_server_on_shm_failure(tmp_path, monkeypatch):
    """A fatal /dev/shm allocation error in the scatter pool is not swallowed:
    it records _scatter_error and triggers server restart under serve()."""
    srv = gpu_server.Server(
        str(tmp_path / "ngmix.sock"), str(tmp_path / "stats.json"), batch_size=8
    )

    def fail_alloc(*args, **kwargs):
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(gpu_server, "_alloc_shm", fail_alloc)
    restarted = []
    monkeypatch.setattr(srv, "_restart_process", lambda exc: restarted.append(exc))

    req = types.SimpleNamespace(
        out_lock=gpu_server.threading.Lock(),
        out=None,
        out_meta=None,
        out_fd=None,
        out_mm=None,
        n=2,
        done=0,
        hid=None,
        rid=1,
        close_out=lambda unlink=False: None,
    )
    out_host = {"flags": np.zeros(2, dtype=np.int32)}

    # Outside serve(), raises without restarting and records _scatter_error.
    with pytest.raises(OSError, match="No space left on device"):
        srv._scatter_task(req, 0, 2, out_host, 0)
    assert isinstance(srv._scatter_error, OSError)
    assert restarted == []

    # Under serve(), triggers _restart_process before propagating.
    srv._in_serve = True
    with pytest.raises(OSError, match="No space left on device"):
        srv._scatter_task(req, 0, 2, out_host, 0)
    assert len(restarted) == 1
    assert isinstance(restarted[0], OSError)
