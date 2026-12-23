"""Fixtures shared by the module tests."""

import functools

import pytest


@pytest.fixture
def small_jax_batches(monkeypatch):
    """ngmix's JAX engine in batches of 4 objects. It pads every call to its
    batch, 512 on a GPU, which a CPU takes minutes to fit."""
    from shapepipe.modules.ngmix_package import jax_backend

    monkeypatch.setattr(
        jax_backend, "JaxEngine",
        functools.partial(jax_backend.JaxEngine, batch_size=4))
