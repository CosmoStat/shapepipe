"""ONE PREPARED TILE SHARED ACROSS DETECTION, PHOTOMETRY, AND SHAPE FITTING.

Stores a tile's small metadata in ``tile.pkl`` and its full-size 2D pixel
planes as uncompressed ``.npy`` files in one node-local directory
(``$SP_RUN/prepared/``), opened read-only via ``np.load(..., mmap_mode="r")``
so all ``tile_ngmix`` chunks and ``tile_aperture`` share one OS page-cache copy
with zero per-process heap duplication. Imports no JAX or Numba.
"""

from __future__ import annotations

import pickle
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.utilities.hsc import AstrometricOffset, HscCoaddPsf


def add_mask_bit(
    mask: np.ndarray,
    mask_bits: dict[str, int],
    name: str,
    cells: np.ndarray,
    cell_size: int,
) -> dict[str, int]:
    """OR a cell-resolution boolean mask into ``mask`` under bit ``name``."""
    bits = dict(mask_bits)
    bit = bits.get(name, (max(bits.values()) + 1) if bits else 0)
    bits[name] = bit
    rows = cell_size * cells.shape[0]
    cols = cell_size * cells.shape[1]
    expanded = cells.repeat(cell_size, axis=0).repeat(cell_size, axis=1)
    mask[:rows, :cols][expanded] |= np.int32(1 << bit)
    return bits


@dataclass
class PreparedBand:
    """Calibrated coadd band view from a :class:`PreparedTile`."""

    band: str
    image: np.ndarray
    ivar: np.ndarray
    header: fits.Header
    psf: np.ndarray | None
    wing_corr: float
    info: dict[str, Any]


@dataclass
class PreparedHscZ:
    """Subaru HSC z coadd view from a :class:`PreparedTile`."""

    path: str
    image: np.ndarray
    mask: np.ndarray
    variance: np.ndarray
    wcs_header: fits.Header
    mask_bits: dict[str, int]
    variance_scale: float = 1.0
    astrometric_offset: AstrometricOffset | None = None
    align_error: str | None = None
    _psf: Any = None

    @property
    def wcs(self) -> WCS:
        return WCS(self.wcs_header)

    @property
    def psf(self) -> HscCoaddPsf:
        """Lazily loaded :class:`shapepipe.utilities.hsc.HscCoaddPsf`."""
        if self._psf is None:
            self._psf = HscCoaddPsf(self.path)
        return self._psf


class PreparedTile:
    """Node-local prepared tile written once and mapped read-only downstream."""

    def __init__(
        self,
        meta: dict[str, Any],
        *,
        band_arrays: dict[str, tuple[np.ndarray, np.ndarray]] | None = None,
        hsc_z_data: PreparedHscZ | None = None,
        root: Path | None = None,
    ):
        self.meta = meta
        self._band_arrays = dict(band_arrays) if band_arrays else {}
        self._hsc_z_data = hsc_z_data
        self.root = Path(root) if root is not None else None
        self._mmaps: list[np.memmap] = []

    @property
    def tile_id(self) -> str:
        return str(self.meta["tile_id"])

    @property
    def shape(self) -> tuple[int, int]:
        h, w = self.meta["shape"]
        return int(h), int(w)

    @property
    def bands(self) -> tuple[str, ...]:
        return tuple(self.meta.get("bands", ()))

    @property
    def has_hsc_z(self) -> bool:
        return self.meta.get("hsc_z") is not None or self._hsc_z_data is not None

    def _open_mmap(self, path: Path) -> np.ndarray:
        arr = np.load(path, mmap_mode="r")
        if isinstance(arr, np.memmap):
            self._mmaps.append(arr)
        return arr

    def close(self) -> None:
        """Close any open read-only memory-mapped arrays."""
        for mm in self._mmaps:
            try:
                if getattr(mm, "_mmap", None) is not None:
                    mm._mmap.close()
            except OSError:
                pass
        self._mmaps.clear()

    def __enter__(self) -> PreparedTile:
        return self

    def __exit__(self, *_exc) -> None:
        self.close()

    def save(
        self,
        prep_dir: str | Path,
        *,
        save_bands: bool = False,
        save_r: bool = False,
    ) -> Path:
        """Write ``tile.pkl`` and uncompressed ``.npy`` planes into ``prep_dir``."""
        dest = Path(prep_dir)
        dest.mkdir(parents=True, exist_ok=True)
        meta = dict(self.meta)

        if self._hsc_z_data is not None:
            hz = self._hsc_z_data
            np.save(dest / "hsc_z_image.npy", np.asarray(hz.image, dtype=np.float32))
            np.save(dest / "hsc_z_mask.npy", np.asarray(hz.mask, dtype=np.int32))
            np.save(dest / "hsc_z_variance.npy", np.asarray(hz.variance, dtype=np.float32))
            meta["hsc_z"] = {
                "path": str(hz.path),
                "wcs_header": hz.wcs_header.tostring(sep="\n"),
                "mask_bits": {str(k): int(v) for k, v in hz.mask_bits.items()},
                "variance_scale": float(hz.variance_scale),
                "astrometric_offset": hz.astrometric_offset,
                "align_error": hz.align_error,
            }

        if save_bands:
            for b in self.bands:
                if b not in self._band_arrays or (b == "r" and not save_r):
                    continue
                img_b, iv_b = self._band_arrays[b]
                np.save(dest / f"{b}_image.npy", np.asarray(img_b, dtype=np.float32))
                np.save(dest / f"{b}_ivar.npy", np.asarray(iv_b, dtype=np.float32))

        with open(dest / "tile.pkl", "wb") as f:
            pickle.dump(meta, f, protocol=pickle.HIGHEST_PROTOCOL)

        self.meta = meta
        self.root = dest
        return dest

    @classmethod
    def open(cls, prep_dir: str | Path) -> PreparedTile:
        """Open a prepared tile directory for lazy read-only mmap access."""
        root = Path(prep_dir)
        with open(root / "tile.pkl", "rb") as f:
            meta = pickle.load(f)
        return cls(meta, root=root)

    def hsc_z(self) -> PreparedHscZ | None:
        """Return a read-only :class:`PreparedHscZ` view, or ``None`` if absent."""
        if self._hsc_z_data is not None:
            return self._hsc_z_data
        hz_meta = self.meta.get("hsc_z")
        if hz_meta is None or self.root is None:
            return None
        return PreparedHscZ(
            path=str(hz_meta["path"]),
            image=self._open_mmap(self.root / "hsc_z_image.npy"),
            mask=self._open_mmap(self.root / "hsc_z_mask.npy"),
            variance=self._open_mmap(self.root / "hsc_z_variance.npy"),
            wcs_header=fits.Header.fromstring(hz_meta["wcs_header"], sep="\n"),
            mask_bits={str(k): int(v) for k, v in hz_meta["mask_bits"].items()},
            variance_scale=float(hz_meta.get("variance_scale", 1.0)),
            astrometric_offset=hz_meta.get("astrometric_offset"),
            align_error=hz_meta.get("align_error"),
        )

    def band(self, name: str) -> PreparedBand:
        """Return calibrated band arrays and metadata for photometry band ``name``."""
        if name not in self.bands:
            raise KeyError(
                f"Band {name!r} not in PreparedTile {self.tile_id} (have {self.bands})"
            )
        slot = self.bands.index(name)
        info = dict(self.meta.get("band_info", {}).get(name, {}))
        hdr_raw = self.meta["wcs_headers"][name]
        hdr = (
            hdr_raw.copy()
            if isinstance(hdr_raw, fits.Header)
            else fits.Header.fromstring(hdr_raw, sep="\n")
        )
        psf_all = self.meta.get("psf")
        psf_b = None if psf_all is None else psf_all[:, slot]
        wing = float(
            self.meta.get("wing_corr", {}).get(name, info.get("psf_wing_corr", 1.0))
        )

        if name in self._band_arrays:
            img_b, iv_b = self._band_arrays[name]
        elif self.root is not None:
            im_path = self.root / f"{name}_image.npy"
            iv_path = self.root / f"{name}_ivar.npy"
            if not (im_path.exists() and iv_path.exists()):
                raise FileNotFoundError(
                    f"PreparedTile {self.tile_id}: pixel planes for band {name!r} "
                    f"were not saved in {self.root}"
                )
            img_b = self._open_mmap(im_path)
            iv_b = self._open_mmap(iv_path)
        else:
            raise KeyError(
                f"PreparedTile {self.tile_id}: no arrays in memory or on disk for {name!r}"
            )

        return PreparedBand(
            band=name,
            image=img_b,
            ivar=iv_b,
            header=hdr,
            psf=psf_b,
            wing_corr=wing,
            info=info,
        )
