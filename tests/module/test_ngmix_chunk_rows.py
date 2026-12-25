"""ngmix's chunks select catalogue rows, or patches of the tile, by position."""

import pytest

from shapepipe.modules.ngmix_package.exposures import N_PATCHES, patch_range
from shapepipe.modules.ngmix_package.ngmix import chunk_rows


def test_unbounded_and_empty_chunks():
    assert chunk_rows(5, -1, -1) == range(0, 5)
    assert chunk_rows(5, 3, -1) == range(2, 5)
    assert chunk_rows(5, -1, 2) == range(0, 2)
    assert len(chunk_rows(5, 6, 5)) == 0


@pytest.mark.parametrize("n_chunks", [1, 7, 16])
def test_chunks_cover_every_patch_once(n_chunks):
    rows = [chunk_rows(N_PATCHES, *patch_range(k, n_chunks)) for k in range(1, n_chunks + 1)]
    assert [i for chunk in rows for i in chunk] == list(range(N_PATCHES))
    assert max(map(len, rows)) == -(-N_PATCHES // n_chunks)
