"""JAX PIXEL-LEVEL PSF PACKAGE.

Unified, differentiable, Fisher-optimal pixel-level PSF modeling across all 40
MegaCam CCDs directly inside ShapePipe:
- Standalone zero-PSFEx, zero-HSM non-affine 40-CCD pixel PSF (``rung2_nonaffine``),
- PSFEx-based pixel-Fisher layer (``rung1_fisher``),
- Physical 12-parameter MegaCam WFC chromatic optics + Maunakea DCR + Pickles
  stellar locus + PhotoPipe BPZ ``(Z_B, T_B)`` galaxy hook (``chromatic``),
- Disjoint 50/50 KD-tree star-split support (``full`` / ``A`` / ``B``) and
  standard PSFEx-compatible ``.psf`` I/O (``pipeline``).
"""

from shapepipe.modules.jax_psf_package.data import (
    ExposureData,
    attach_star_colours,
    load_exposure_from_ccds,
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
    "attach_star_colours",
    "evaluate_chromatic_from_header",
    "load_exposure_from_ccds",
    "load_exposure_from_files",
    "load_exposure_from_tar",
    "spectral_moments_from_bpz",
]
