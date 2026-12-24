"""JAX PIXEL-LEVEL PSF PACKAGE.

One differentiable, Fisher-optimal PSF model of the pixels of an exposure's stars across
all 40 MegaCam CCDs:

- the non-affine 40-CCD pixel PSF (``rung2_nonaffine``), without PSFEx or HSM,
- the MegaCam WFC's chromatic optics and Maunakea's differential refraction, with the
  colours of stars and galaxies (``chromatic``, ``bpz_chromatic``),
- exposures to PSFEx-compatible ``.psf`` files (``pipeline``).
"""

from shapepipe.modules.jax_psf_package.data import (
    ExposureData,
    load_exposure_from_files,
    load_exposure_from_tar,
)

_CHROMATIC_EXPORTS = frozenset(
    {
        "ChromaticConfig",
        "MEGACAM_CALIBRATED_PHYS",
        "PhysicalChromaticParams",
        "apply_chromatic_psf_shift",
        "evaluate_chromatic_from_header",
        "spectral_moments_from_bpz",
    }
)


def __getattr__(name: str) -> object:
    """Lazily load JAX chromatic helpers so pure-NumPy submodules work without JAX."""
    if name in _CHROMATIC_EXPORTS:
        from shapepipe.modules.jax_psf_package import chromatic

        return getattr(chromatic, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    """List eagerly loaded and lazily exported public attributes."""
    return sorted(set(globals()) | set(__all__))


__all__ = [
    "ChromaticConfig",
    "ExposureData",
    "MEGACAM_CALIBRATED_PHYS",
    "PhysicalChromaticParams",
    "apply_chromatic_psf_shift",
    "evaluate_chromatic_from_header",
    "load_exposure_from_files",
    "load_exposure_from_tar",
    "spectral_moments_from_bpz",
]
