"""JAX'S COMPILED PROGRAMS, KEPT ON DISK.

The steps of a run that use JAX compile a program once and read it from
``$SP_JAX_CACHE_DIR`` afterwards, in whatever process they run.

"""

import os
import uuid


def use():
    """Keep compiled programs in ``$SP_JAX_CACHE_DIR``; without it, do nothing."""
    cache_dir = os.environ.get("SP_JAX_CACHE_DIR")
    if not cache_dir:
        return
    import jax

    jax.config.update("jax_compilation_cache_dir", cache_dir)
    if "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS" not in os.environ:
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 0.0)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)
    write_atomically()


def write_atomically():
    """Make JAX's unbounded file compilation cache publish entries atomically.

    With default ``max_size = -1`` (``eviction_enabled = False``), JAX's
    ``LRUCache.put`` writes directly to the final cache path without locking,
    leaving concurrent processes across cores or nodes exposed to truncated
    reads and permanently corrupted entries. Writing to a unique temp file and
    calling ``os.replace`` makes cache writes atomic on local disk, NFS, and
    Lustre.
    """
    try:
        from jax._src.lru_cache import _CACHE_SUFFIX, LRUCache
    except ImportError:
        return
    if getattr(LRUCache.put, "_sp_atomic", False):
        return
    orig_put = LRUCache.put

    def _atomic_put(self, key: str, value: bytes) -> None:
        if self.eviction_enabled:
            return orig_put(self, key, value)
        if not key:
            raise ValueError("key cannot be empty")
        cache_path = self.path / f"{key}{_CACHE_SUFFIX}"
        if cache_path.exists():
            return
        tmp = self.path / (
            f".{key}.{os.getpid()}.{uuid.uuid4().hex}{_CACHE_SUFFIX}.tmp"
        )
        try:
            tmp.write_bytes(value)
            os.replace(tmp, cache_path)
        finally:
            tmp.unlink(missing_ok=True)

    _atomic_put._sp_atomic = True
    LRUCache.put = _atomic_put
