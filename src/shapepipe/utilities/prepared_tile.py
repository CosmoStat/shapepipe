"""ONE PREPARED TILE SHARED ACROSS DETECTION, PHOTOMETRY, AND SHAPE FITTING.

Stores a tile's calibrated coadd planes, coarse sky and noise maps, empirical
pixel PSFs, per-band lone-light masks, and Subaru HSC z coadd products in one
node-local directory (``$SP_RUN/prepared/``) so downstream stages read them
without re-opening coadd FITS files or duplicating arrays across processes.

Every 2D pixel plane is an uncompressed ``.npy`` file opened read-only via
``np.load(..., mmap_mode="r")`` (``MAP_SHARED``), so all ``tile_ngmix`` chunk
processes and ``tile_aperture`` share one physical OS page-cache copy with no
per-process heap duplication. This module imports no JAX or Numba.
"""

from __future__ import annotations

import json
import os
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.utilities.hsc import AstrometricOffset, HscCoaddPsf

FORMAT_VERSION = 1

# Same HSC mask planes that tractor_package.tile.load_band_image masks out
# when constructing photometry inverse variance.
HSC_PHOT_BAD_PLANES: tuple[str, ...] = (
    "BAD",
    "SAT",
    "NO_DATA",
    "CR",
    "UNMASKEDNAN",
    "SUSPECT",
)


def upsample_bilinear(
    grid: np.ndarray, out_shape: tuple[int, int]
) -> np.ndarray:
    """Separable float32 bilinear upsampling from a coarse mesh."""
    gh, gw = grid.shape
    oh, ow = out_shape
    gy = np.linspace(0.0, gh - 1, oh, dtype=np.float32)
    gx = np.linspace(0.0, gw - 1, ow, dtype=np.float32)
    y0 = np.floor(gy).astype(np.int32)
    x0 = np.floor(gx).astype(np.int32)
    y1 = np.minimum(y0 + 1, gh - 1)
    x1 = np.minimum(x0 + 1, gw - 1)
    fy = (gy - y0)[:, None]
    fx = (gx - x0)[None, :]
    g32 = np.asarray(grid, dtype=np.float32)
    rows = g32[y0] * (1.0 - fy) + g32[y1] * fy
    return (rows[:, x0] * (1.0 - fx) + rows[:, x1] * fx).astype(np.float32)


def apply_cell_mask(
    ivar: np.ndarray, mask_cells: np.ndarray, cell_size: int
) -> np.ndarray:
    """Zero ``ivar`` in place on cells where ``mask_cells`` is True."""
    rows = cell_size * mask_cells.shape[0]
    cols = cell_size * mask_cells.shape[1]
    ivar[:rows, :cols][
        mask_cells.repeat(cell_size, axis=0).repeat(cell_size, axis=1)
    ] = 0.0
    return ivar


def _offset_to_dict(
    offset: AstrometricOffset | None,
) -> dict[str, Any] | None:
    if offset is None:
        return None
    return {
        "dra_arcsec": float(offset.dra_arcsec),
        "ddec_arcsec": float(offset.ddec_arcsec),
        "err_ra_arcsec": float(offset.err_ra_arcsec),
        "err_dec_arcsec": float(offset.err_dec_arcsec),
        "scatter_ra_arcsec": float(offset.scatter_ra_arcsec),
        "scatter_dec_arcsec": float(offset.scatter_dec_arcsec),
        "n_matched": int(offset.n_matched),
    }


def _offset_from_dict(data: dict[str, Any] | None) -> AstrometricOffset | None:
    if data is None:
        return None
    return AstrometricOffset(
        dra_arcsec=float(data["dra_arcsec"]),
        ddec_arcsec=float(data["ddec_arcsec"]),
        err_ra_arcsec=float(data["err_ra_arcsec"]),
        err_dec_arcsec=float(data["err_dec_arcsec"]),
        scatter_ra_arcsec=float(data["scatter_ra_arcsec"]),
        scatter_dec_arcsec=float(data["scatter_dec_arcsec"]),
        n_matched=int(data["n_matched"]),
    )


@dataclass
class PreparedBand:
    """Calibrated coadd band view from a :class:`PreparedTile`."""

    band: str
    image: np.ndarray
    ivar: np.ndarray
    header: fits.Header
    psf: np.ndarray | None
    wing_corr: float
    flux_scatter: float
    noise_corr: float
    sky_mesh: np.ndarray | None
    sig_mesh: np.ndarray | None
    lone_mask: np.ndarray | None
    lone_mask_cell: int
    info: dict[str, Any]


@dataclass
class PreparedHscZ:
    """Subaru HSC z coadd view from a :class:`PreparedTile`."""

    path: str
    same_as_phot_z: bool
    image: np.ndarray
    mask: np.ndarray
    variance: np.ndarray
    wcs_header: fits.Header
    mask_bits: dict[str, int]
    variance_scale: float
    astrometric_offset: AstrometricOffset | None
    align_error: str | None = None
    lone_mask: np.ndarray | None = None
    lone_mask_cell: int = 10
    lone_mask_applied: bool = False
    _psf: Any = None

    @property
    def wcs(self) -> WCS:
        return WCS(self.wcs_header)

    @property
    def psf(self) -> HscCoaddPsf:
        """Lazily loaded :class:`shapepipe.utilities.hsc.HscCoaddPsf` from archive HDUs."""
        if self._psf is None:
            self._psf = HscCoaddPsf(self.path)
        return self._psf


class PreparedTile:
    """Prepared tile container shared between detection, photometry, and shapes.

    Constructed either in memory by the unified tile stage (before calling
    :meth:`save`) or opened read-only from disk with :meth:`open`.
    """

    def __init__(
        self,
        manifest: dict[str, Any],
        *,
        psf: np.ndarray | None = None,
        psf_stars_x: np.ndarray | None = None,
        psf_stars_y: np.ndarray | None = None,
        sky_mesh: np.ndarray | None = None,
        sig_mesh: np.ndarray | None = None,
        ebv: np.ndarray | None = None,
        lone_masks: dict[str, np.ndarray] | None = None,
        band_arrays: dict[str, tuple[np.ndarray, np.ndarray]] | None = None,
        hsc_z_data: PreparedHscZ | None = None,
        root: Path | None = None,
    ):
        self.manifest = manifest
        self.psf = psf
        self.psf_stars_x = psf_stars_x
        self.psf_stars_y = psf_stars_y
        self.sky_mesh = sky_mesh
        self.sig_mesh = sig_mesh
        self.ebv = ebv
        self.lone_masks = dict(lone_masks) if lone_masks else {}
        self._band_arrays = dict(band_arrays) if band_arrays else {}
        self._hsc_z_data = hsc_z_data
        self.root = Path(root) if root is not None else None
        self._mmaps: list[np.memmap] = []

    @property
    def tile_id(self) -> str:
        return str(self.manifest["tile_id"])

    @property
    def bands(self) -> tuple[str, ...]:
        return tuple(self.manifest.get("bands", ()))

    @property
    def shape(self) -> tuple[int, int]:
        h, w = self.manifest["shape"]
        return int(h), int(w)

    @property
    def lone_mask_cell(self) -> int:
        return int(self.manifest.get("lone_mask_cell", 10))

    @property
    def has_hsc_z(self) -> bool:
        return self.manifest.get("hsc_z") is not None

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

    def save(self, prep_dir: str | Path, *, save_r: bool = False) -> Path:
        """Write this prepared tile atomically into ``prep_dir``."""
        dest = Path(prep_dir)
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.parent / f".{dest.name}.{os.getpid()}.tmp"
        if tmp.exists():
            shutil.rmtree(tmp)
        tmp.mkdir(parents=True)
        try:
            manifest = dict(self.manifest)
            manifest["format_version"] = FORMAT_VERSION

            # Write Subaru HSC z raw planes + pre-parsed CoaddPsf once.
            hsc_z_meta = manifest.get("hsc_z")
            same_z = False
            if self._hsc_z_data is not None:
                zdir = tmp / "hsc_z"
                zdir.mkdir()
                np.save(zdir / "image.npy", np.asarray(self._hsc_z_data.image, dtype=np.float32))
                np.save(zdir / "mask.npy", np.asarray(self._hsc_z_data.mask, dtype=np.int32))
                np.save(zdir / "variance.npy", np.asarray(self._hsc_z_data.variance, dtype=np.float32))
                same_z = bool(self._hsc_z_data.same_as_phot_z)
                hsc_z_meta = {
                    "path": str(self._hsc_z_data.path),
                    "same_as_phot_z": same_z,
                    "wcs_header": self._hsc_z_data.wcs_header.tostring(sep="\n"),
                    "mask_bits": {str(k): int(v) for k, v in self._hsc_z_data.mask_bits.items()},
                    "variance_scale": float(self._hsc_z_data.variance_scale),
                    "lone_mask_applied_to_hsc_z": bool(self._hsc_z_data.lone_mask_applied),
                    "astrometric_offset": _offset_to_dict(self._hsc_z_data.astrometric_offset),
                    "align_error": self._hsc_z_data.align_error,
                }
                manifest["hsc_z"] = hsc_z_meta

            # Write calibrated photometry planes (skip r unless requested, and
            # skip z when deduplicated with hsc_z).
            saved_bands: list[str] = []
            bdir = tmp / "bands"
            for b in self.bands:
                if b not in self._band_arrays:
                    continue
                if b == "r" and not save_r:
                    continue
                if b == "z" and same_z:
                    continue
                bdir.mkdir(exist_ok=True)
                img_b, iv_b = self._band_arrays[b]
                np.save(bdir / f"{b}_image.npy", np.asarray(img_b, dtype=np.float32))
                np.save(bdir / f"{b}_ivar.npy", np.asarray(iv_b, dtype=np.float32))
                saved_bands.append(b)
            manifest["saved_band_planes"] = saved_bands

            # Write compact calibration, PSF, sky/noise meshes, and lone masks.
            cal: dict[str, np.ndarray] = {}
            if self.psf is not None:
                cal["psf"] = np.asarray(self.psf, dtype=np.float32)
            if self.psf_stars_x is not None:
                cal["psf_stars_x"] = np.asarray(self.psf_stars_x, dtype=np.float64)
            if self.psf_stars_y is not None:
                cal["psf_stars_y"] = np.asarray(self.psf_stars_y, dtype=np.float64)
            if self.sky_mesh is not None:
                cal["sky_mesh"] = np.asarray(self.sky_mesh, dtype=np.float32)
            if self.sig_mesh is not None:
                cal["sig_mesh"] = np.asarray(self.sig_mesh, dtype=np.float32)
            if self.ebv is not None:
                cal["ebv"] = np.asarray(self.ebv, dtype=np.float32)
            for b, m in self.lone_masks.items():
                cal[f"lone_mask_{b}"] = np.asarray(m, dtype=bool)
            np.savez(tmp / "cal.npz", **cal)

            (tmp / "manifest.json").write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n"
            )

            if dest.exists():
                shutil.rmtree(dest)
            tmp.rename(dest)
        except BaseException:
            if tmp.exists():
                shutil.rmtree(tmp, ignore_errors=True)
            raise
        self.manifest = manifest
        self.root = dest
        return dest

    @classmethod
    def open(cls, prep_dir: str | Path) -> PreparedTile:
        """Open a prepared tile directory for lazy read-only mmap access."""
        root = Path(prep_dir)
        manifest = json.loads((root / "manifest.json").read_text())
        ver = int(manifest.get("format_version", 0))
        if ver != FORMAT_VERSION:
            raise ValueError(
                f"Unsupported PreparedTile format_version={ver} in {root} "
                f"(expected {FORMAT_VERSION})"
            )
        lone_masks: dict[str, np.ndarray] = {}
        psf = psf_stars_x = psf_stars_y = sky_mesh = sig_mesh = ebv = None
        cal_path = root / "cal.npz"
        if cal_path.exists():
            with np.load(cal_path, allow_pickle=False) as z:
                if "psf" in z:
                    psf = z["psf"]
                if "psf_stars_x" in z:
                    psf_stars_x = z["psf_stars_x"]
                if "psf_stars_y" in z:
                    psf_stars_y = z["psf_stars_y"]
                if "sky_mesh" in z:
                    sky_mesh = z["sky_mesh"]
                if "sig_mesh" in z:
                    sig_mesh = z["sig_mesh"]
                if "ebv" in z:
                    ebv = z["ebv"]
                for k in z.files:
                    if k.startswith("lone_mask_"):
                        lone_masks[k.removeprefix("lone_mask_")] = z[k]
        return cls(
            manifest,
            psf=psf,
            psf_stars_x=psf_stars_x,
            psf_stars_y=psf_stars_y,
            sky_mesh=sky_mesh,
            sig_mesh=sig_mesh,
            ebv=ebv,
            lone_masks=lone_masks,
            root=root,
        )

    def hsc_z(self, *, apply_lone_mask: bool | None = None) -> PreparedHscZ | None:
        """Return a read-only :class:`PreparedHscZ` view, or ``None`` if absent."""
        if self._hsc_z_data is not None:
            if apply_lone_mask is None or apply_lone_mask == self._hsc_z_data.lone_mask_applied:
                return self._hsc_z_data
            return PreparedHscZ(
                path=self._hsc_z_data.path,
                same_as_phot_z=self._hsc_z_data.same_as_phot_z,
                image=self._hsc_z_data.image,
                mask=self._hsc_z_data.mask,
                variance=self._hsc_z_data.variance,
                wcs_header=self._hsc_z_data.wcs_header,
                mask_bits=self._hsc_z_data.mask_bits,
                variance_scale=self._hsc_z_data.variance_scale,
                astrometric_offset=self._hsc_z_data.astrometric_offset,
                align_error=self._hsc_z_data.align_error,
                lone_mask=self._hsc_z_data.lone_mask,
                lone_mask_cell=self._hsc_z_data.lone_mask_cell,
                lone_mask_applied=bool(apply_lone_mask),
                _psf=self._hsc_z_data._psf,
            )
        meta = self.manifest.get("hsc_z")
        if meta is None or self.root is None:
            return None
        zdir = self.root / "hsc_z"
        applied = (
            bool(meta.get("lone_mask_applied_to_hsc_z", False))
            if apply_lone_mask is None
            else bool(apply_lone_mask)
        )
        return PreparedHscZ(
            path=str(meta["path"]),
            same_as_phot_z=bool(meta["same_as_phot_z"]),
            image=self._open_mmap(zdir / "image.npy"),
            mask=self._open_mmap(zdir / "mask.npy"),
            variance=self._open_mmap(zdir / "variance.npy"),
            wcs_header=fits.Header.fromstring(meta["wcs_header"], sep="\n"),
            mask_bits={str(k): int(v) for k, v in meta["mask_bits"].items()},
            variance_scale=float(meta.get("variance_scale", 1.0)),
            astrometric_offset=_offset_from_dict(meta.get("astrometric_offset")),
            align_error=meta.get("align_error"),
            lone_mask=self.lone_masks.get("z"),
            lone_mask_cell=self.lone_mask_cell,
            lone_mask_applied=applied,
        )

    def _reconstruct_z_from_hsc(
        self, sky_mesh: np.ndarray, info: dict[str, Any], apply_lone_mask: bool
    ) -> tuple[np.ndarray, np.ndarray]:
        """Reconstruct calibrated photometry ``(image, ivar)`` from raw ``hsc_z``."""
        hz = self.hsc_z()
        if hz is None:
            raise FileNotFoundError(
                f"PreparedTile {self.tile_id}: z deduplicated against hsc_z, "
                "but hsc_z planes are missing"
            )
        raw_im = hz.image
        raw_mk = hz.mask
        raw_vr = hz.variance
        bad = np.zeros(raw_mk.shape, dtype=bool)
        for plane in HSC_PHOT_BAD_PLANES:
            bit = hz.mask_bits.get(plane)
            if bit is not None:
                bad |= (raw_mk & (1 << int(bit))) != 0
        iv_raw = np.where(
            np.isfinite(raw_vr) & (raw_vr > 0.0) & (~bad) & np.isfinite(raw_im),
            1.0 / np.maximum(raw_vr, 1e-30),
            0.0,
        ).astype(np.float32)
        good = np.isfinite(raw_im) & (raw_im != 0.0) & (iv_raw > 0.0)
        im_clean = np.where(good, raw_im, 0.0).astype(np.float32)
        iv_clean = np.where(good, iv_raw, 0.0).astype(np.float32)
        bkg_full = upsample_bilinear(sky_mesh, im_clean.shape)
        img_sub = np.where(good, im_clean - bkg_full, 0.0).astype(np.float32)
        scale = np.float32(info.get("ivar_scale", 1.0))
        iv_cal = (iv_clean * scale).astype(np.float32)
        lone = self.lone_masks.get("z")
        if apply_lone_mask and lone is not None:
            apply_cell_mask(iv_cal, lone, self.lone_mask_cell)
        return img_sub, iv_cal

    def band(self, name: str, *, apply_lone_mask: bool = True) -> PreparedBand:
        """Return calibrated band arrays and metadata for photometry band ``name``."""
        if name not in self.bands:
            raise KeyError(
                f"Band {name!r} not in PreparedTile {self.tile_id} (have {self.bands})"
            )
        slot = self.bands.index(name)
        info = dict(self.manifest["band_info"][name])
        hdr = fits.Header.fromstring(self.manifest["wcs_headers"][name], sep="\n")
        psf_b = None if self.psf is None else self.psf[:, slot]
        sky_b = None if self.sky_mesh is None else self.sky_mesh[slot]
        sig_b = None if self.sig_mesh is None else self.sig_mesh[slot]
        lone_b = self.lone_masks.get(name)

        if name in self._band_arrays:
            img_b, iv_b = self._band_arrays[name]
        elif self.root is not None:
            im_path = self.root / "bands" / f"{name}_image.npy"
            iv_path = self.root / "bands" / f"{name}_ivar.npy"
            if im_path.exists() and iv_path.exists():
                img_b = self._open_mmap(im_path)
                iv_b = self._open_mmap(iv_path)
            elif (
                name == "z"
                and self.has_hsc_z
                and self.manifest["hsc_z"].get("same_as_phot_z")
            ):
                if sky_b is None:
                    raise ValueError(
                        f"PreparedTile {self.tile_id}: missing sky_mesh for z reconstruction"
                    )
                img_b, iv_b = self._reconstruct_z_from_hsc(
                    sky_b, info, apply_lone_mask=apply_lone_mask
                )
            else:
                raise FileNotFoundError(
                    f"PreparedTile {self.tile_id}: pixel planes for band {name!r} "
                    f"were not saved in {self.root}"
                )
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
            wing_corr=float(info.get("psf_wing_corr", 1.0)),
            flux_scatter=float(info.get("psf_flux_scatter", 0.0)),
            noise_corr=float(info.get("noise_corr", 1.0)),
            sky_mesh=sky_b,
            sig_mesh=sig_b,
            lone_mask=lone_b,
            lone_mask_cell=self.lone_mask_cell,
            info=info,
        )
