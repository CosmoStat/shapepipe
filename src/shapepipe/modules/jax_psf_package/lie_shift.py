"""CHROMATIC PSF STAMPS IN ONE JITTED JAX CALL.

Evaluates a ``.psf`` model at many positions, moves each stamp by its object's
chromatic ``(dg1, dg2, dlnT)`` and resamples it onto the native pixel grid, all
in one compiled function. It is the opt-in counterpart of the numpy path in
:func:`shapepipe.modules.psfex_interp_package.psfex_interp.evaluate_psfex`,
which builds the same stamps and resamples them one at a time.
"""

from functools import partial

import jax
import jax.numpy as jnp
import numpy as np

from shapepipe.modules.jax_psf_package.render import (
    _resample_matrix_1d,
    stamp_lie_derivatives,
)

# Objects per compiled call. The last chunk of a CCD is padded to this size, so
# every CCD of a tile reuses one compilation.
CHUNK = 512

# Zero padding of the derivative FFTs: 51 + 2 * 15 = 81 = 3**4. The renderer's
# default of 16 gives 83, a prime length.
DERIVATIVE_PAD = 15


@partial(jax.jit, static_argnums=(6, 7, 8, 9))
def _render_chunk(
    coeffs, basis, delta3, derivatives, off_x, off_y,
    sampling, n_native, lanczos_a, own_derivatives,
):
    stamps = jnp.tensordot(coeffs, basis, axes=(1, 0))
    if own_derivatives:
        _, _, dg1, dg2, dlnt = stamp_lie_derivatives(
            stamps, jnp.zeros((len(stamps), 2)), DERIVATIVE_PAD
        )
        stamps = (
            stamps
            + delta3[:, 0, None, None] * dg1
            + delta3[:, 1, None, None] * dg2
            + delta3[:, 2, None, None] * dlnt
        )
    else:
        stamps = stamps + jnp.tensordot(delta3, derivatives, axes=(1, 0))

    matrix = jax.vmap(
        lambda off: _resample_matrix_1d(
            stamps.shape[-1], n_native, sampling, off, a=lanczos_a
        )
    )
    return matrix(off_y) @ stamps @ jnp.swapaxes(matrix(off_x), 1, 2)


def chromatic_stamps(
    coeffs, basis, delta3, derivatives, offsets, sampling, lanczos_a,
    own_derivatives=False,
):
    """Native-pixel chromatic PSF stamps ``(N, n_native, n_native)``.

    Parameters
    ----------
    coeffs : numpy.ndarray
        ``(N, K)`` coefficient of each model plane at each object
    basis : numpy.ndarray
        ``(K, n_model, n_model)`` model planes
    delta3 : numpy.ndarray
        ``(N, 3)`` chromatic ``(dg1, dg2, dlnT)`` of each object
    derivatives : numpy.ndarray
        ``(3, n_model, n_model)`` CCD-mean derivatives of the model stamp with
        respect to ``(g1, g2, ln T)``; unused with ``own_derivatives``
    offsets : numpy.ndarray or None
        ``(N, 2)`` sub-pixel ``(dx, dy)`` of each PSF centre
    sampling, lanczos_a
        As for ``psfex_interp.native_psf_stamps``
    own_derivatives : bool, optional
        Differentiate each object's own stamp instead of using ``derivatives``

    """
    n = len(coeffs)
    n_native = int(basis.shape[-1] * sampling) | 1
    if offsets is None:
        offsets = np.zeros((n, 2))
    basis, derivatives = jnp.asarray(basis), jnp.asarray(derivatives)

    out = np.empty((n, n_native, n_native))
    pending = []
    for start in range(0, n, CHUNK):
        part = slice(start, start + CHUNK)
        pad = ((0, CHUNK - len(coeffs[part])), (0, 0))
        off = np.pad(offsets[part], pad)
        pending.append(
            _render_chunk(
                np.pad(coeffs[part], pad), basis, np.pad(delta3[part], pad),
                derivatives, off[:, 0], off[:, 1],
                float(sampling), n_native, int(lanczos_a), own_derivatives,
            )
        )
    for start, stamps in zip(range(0, n, CHUNK), pending):
        out[start : start + CHUNK] = np.asarray(stamps)[: n - start]
    return out
