"""PHOTOMETRIC CALIBRATION AND PARQUET I/O FOR TRACTOR OUTPUTS.

Converts raw coadd ADU fluxes and errors into dereddened, zero-point calibrated
micro-Jansky fluxes and writes ``tractor_phot-XXX-YYY.parquet`` conforming to
the self-contained ShapePipe interface contract (v1).

"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from .constants import AB_UJY_ZP, BAND_ZP, BANDS


def counts_to_ujy_factor(
    band: str,
    extinction: np.ndarray,
    zpcorr: float = 1.0,
    zp: float | None = None,
) -> np.ndarray:
    """Return multiplicative factor converting coadd counts to dereddened uJy.

    Implements the contract formula:
    ``F [uJy] = counts * 10**(-0.4 * (ZP_b - 23.9))
    * 10**(0.4 * A_b) * ZPCORR_b``.

    Parameters
    ----------
    band : str
        Band name in ``BANDS``.
    extinction : numpy.ndarray
        Per-object Galactic extinction ``EXTINCTION_b`` in magnitudes.
    zpcorr : float, optional
        Per-tile multiplicative star zero-point correction, default ``1.0``.
    zp : float, optional
        Override AB zero point; defaults to ``BAND_ZP[band]``.

    Returns
    -------
    numpy.ndarray
        Float64 per-object scale factor.

    """
    zp_val = BAND_ZP[band] if zp is None else float(zp)
    ext = np.asarray(extinction, dtype=np.float64)
    ext_safe = np.where(np.isfinite(ext), ext, 0.0)
    base = 10.0 ** (-0.4 * (zp_val - AB_UJY_ZP))
    return base * (10.0 ** (0.4 * ext_safe)) * float(zpcorr)


def calibrate_star_zeropoints(
    flux_ujy: np.ndarray,
    ref_flux_ujy: np.ndarray,
    star_mask: np.ndarray,
    min_stars: int = 10,
) -> tuple[float, float, int]:
    """Estimate multiplicative zero-point factor ``ZPCORR`` from clean stars.

    Parameters
    ----------
    flux_ujy : numpy.ndarray
        Measured uncalibrated star fluxes (uJy, dereddened).
    ref_flux_ujy : numpy.ndarray
        Reference star fluxes in the same units.
    star_mask : numpy.ndarray
        Boolean mask selecting clean unsaturated stars.
    min_stars : int, optional
        Minimum valid stars required; returns ``1.0`` below this count.

    Returns
    -------
    tuple of (float, float, int)
        ``(zpcorr, ratio_nmad, n_stars_used)``.

    """
    f_meas = np.asarray(flux_ujy, dtype=np.float64)
    f_ref = np.asarray(ref_flux_ujy, dtype=np.float64)
    sel = (
        np.asarray(star_mask, dtype=bool)
        & np.isfinite(f_meas)
        & np.isfinite(f_ref)
        & (f_meas > 0.0)
        & (f_ref > 0.0)
    )
    n_used = int(np.sum(sel))
    if n_used < min_stars:
        return 1.0, float("nan"), n_used
    ratio = f_ref[sel] / f_meas[sel]
    med = float(np.median(ratio))
    nmad = float(1.4826 * np.median(np.abs(ratio - med)))
    if not np.isfinite(med) or med <= 0.0:
        return 1.0, nmad, n_used
    return med, nmad, n_used


def expected_columns() -> list[str]:
    """Return the exact ordered column list of ``tractor_phot-*.parquet``."""
    cols = ["OBJECT_ID"]
    for b in BANDS:
        cols.extend(
            [
                f"FLUX_{b}",
                f"FLUXERR_{b}",
                f"FLUXERR_TOT_{b}",
                f"FLUXERR_ISO_{b}",
                f"FLUX_GAAP_{b}",
                f"FLUXERR_GAAP_{b}",
                f"FLUX_SW_{b}",
                f"FLUXERR_SW_{b}",
                f"RCHISQ_{b}",
                f"FRACFLUX_{b}",
                f"FRACMASKED_{b}",
                f"OK_{b}",
                f"SKYSIG_{b}",
                f"EXTINCTION_{b}",
            ]
        )
    cols.extend(
        [
            "TRACTOR_RE",
            "TRACTOR_N",
            "TRACTOR_G1",
            "TRACTOR_G2",
            "TRACTOR_DCHI2_PSF",
            "TRACTOR_FLAGS",
        ]
    )
    return cols


def build_photometry_columns(
    object_id: np.ndarray,
    bands_present: list[str],
    raw_fit: dict[str, np.ndarray],
    extinction: dict[str, np.ndarray],
    zpcorr: dict[str, float] | None = None,
    zp_override: dict[str, float] | None = None,
) -> dict[str, np.ndarray]:
    """Assemble contract-compliant columns for all six canonical UNIONS bands.

    Bands absent from ``bands_present`` still appear in the output with ``NaN``
    fluxes/diagnostics and ``OK_b = False``.

    Parameters
    ----------
    object_id : numpy.ndarray
        ``int64`` object identifiers aligned 1-to-1 with ``det_cat``.
    bands_present : list of str
        Ordered list of bands present in ``raw_fit`` arrays' band axis.
    raw_fit : dict of str to numpy.ndarray
        Unscaled fit outputs (in coadd ADU counts) with keys ``flux``,
        ``ferr``, ``ferr_tot``, ``ferr_iso``, ``gaap``, ``gaap_err``,
        ``rchisq``, ``fracflux``, ``fracmasked``, ``ok``, ``skysig``,
        ``re_arcsec``, ``sersic_n``, ``g1``, ``g2``, ``dchi2_psf``, ``flags``.
    extinction : dict of str to numpy.ndarray
        Per-band Galactic extinction ``EXTINCTION_b`` [mag] for every band in
        ``BANDS``.
    zpcorr : dict of str to float, optional
        Multiplicative zero-point corrections per band (defaults to ``1.0``).
    zp_override : dict of str to float, optional
        Optional per-band AB zero points overriding ``BAND_ZP``.

    Returns
    -------
    dict of str to numpy.ndarray
        Ordered mapping of column names to contract-typed NumPy arrays.

    """
    oid = np.asarray(object_id, dtype=np.int64)
    n_obj = len(oid)
    b_index = {b: i for i, b in enumerate(bands_present)}
    zpc = {} if zpcorr is None else zpcorr
    zpo = {} if zp_override is None else zp_override

    cols: dict[str, np.ndarray] = {"OBJECT_ID": oid}
    nan_f32 = np.full(n_obj, np.nan, dtype=np.float32)
    false_b = np.zeros(n_obj, dtype=bool)

    for b in BANDS:
        ext_b = np.asarray(
            extinction.get(b, np.zeros(n_obj, dtype=np.float32)),
            dtype=np.float32,
        )
        if b in b_index:
            bi = b_index[b]
            scale = counts_to_ujy_factor(
                b,
                ext_b,
                zpcorr=zpc.get(b, 1.0),
                zp=zpo.get(b),
            )
            ok_b = np.asarray(raw_fit["ok"][:, bi], dtype=bool)

            def _scale(key: str) -> np.ndarray:
                arr = np.asarray(raw_fit[key][:, bi], dtype=np.float64) * scale
                return np.where(ok_b & np.isfinite(arr), arr, np.nan).astype(
                    np.float32
                )

            def _diag(key: str) -> np.ndarray:
                arr = np.asarray(raw_fit[key][:, bi], dtype=np.float32)
                return np.where(ok_b & np.isfinite(arr), arr, np.nan).astype(
                    np.float32
                )

            cols[f"FLUX_{b}"] = _scale("flux")
            cols[f"FLUXERR_{b}"] = _scale("ferr")
            cols[f"FLUXERR_TOT_{b}"] = _scale("ferr_tot")
            cols[f"FLUXERR_ISO_{b}"] = _scale("ferr_iso")
            cols[f"FLUX_GAAP_{b}"] = _scale("gaap")
            cols[f"FLUXERR_GAAP_{b}"] = _scale("gaap_err")
            cols[f"FLUX_SW_{b}"] = (
                _scale("sw") if "sw" in raw_fit else nan_f32.copy()
            )
            cols[f"FLUXERR_SW_{b}"] = (
                _scale("sw_err") if "sw_err" in raw_fit else nan_f32.copy()
            )
            cols[f"RCHISQ_{b}"] = _diag("rchisq")
            cols[f"FRACFLUX_{b}"] = _diag("fracflux")
            cols[f"FRACMASKED_{b}"] = _diag("fracmasked")
            cols[f"OK_{b}"] = ok_b
            cols[f"SKYSIG_{b}"] = _diag("skysig")
            cols[f"EXTINCTION_{b}"] = ext_b
        else:
            cols[f"FLUX_{b}"] = nan_f32.copy()
            cols[f"FLUXERR_{b}"] = nan_f32.copy()
            cols[f"FLUXERR_TOT_{b}"] = nan_f32.copy()
            cols[f"FLUXERR_ISO_{b}"] = nan_f32.copy()
            cols[f"FLUX_GAAP_{b}"] = nan_f32.copy()
            cols[f"FLUXERR_GAAP_{b}"] = nan_f32.copy()
            cols[f"FLUX_SW_{b}"] = nan_f32.copy()
            cols[f"FLUXERR_SW_{b}"] = nan_f32.copy()
            cols[f"RCHISQ_{b}"] = nan_f32.copy()
            cols[f"FRACFLUX_{b}"] = nan_f32.copy()
            cols[f"FRACMASKED_{b}"] = nan_f32.copy()
            cols[f"OK_{b}"] = false_b.copy()
            cols[f"SKYSIG_{b}"] = nan_f32.copy()
            cols[f"EXTINCTION_{b}"] = ext_b

    cols["TRACTOR_RE"] = np.asarray(raw_fit["re_arcsec"], dtype=np.float32)
    cols["TRACTOR_N"] = np.asarray(raw_fit["sersic_n"], dtype=np.float32)
    cols["TRACTOR_G1"] = np.asarray(raw_fit["g1"], dtype=np.float32)
    cols["TRACTOR_G2"] = np.asarray(raw_fit["g2"], dtype=np.float32)
    cols["TRACTOR_DCHI2_PSF"] = np.asarray(
        raw_fit["dchi2_psf"], dtype=np.float32
    )
    cols["TRACTOR_FLAGS"] = np.asarray(raw_fit["flags"], dtype=np.int32)
    return cols


def write_tractor_parquet(
    output_path: str | Path,
    columns: dict[str, np.ndarray],
    metadata: dict[str, Any] | None = None,
) -> Path:
    """Write ``tractor_phot-XXX-YYY.parquet`` atomically with JSON metadata.

    Parameters
    ----------
    output_path : path-like
        Destination Parquet path.
    columns : dict of str to numpy.ndarray
        Contract-compliant column dictionary from
        :func:`build_photometry_columns`.
    metadata : dict, optional
        Tile metadata (``ZPCORR_b``, ``BANDS_PRESENT``, PSF stats, timings)
        stored under the ``shapepipe_tractor`` Parquet schema metadata key.

    Returns
    -------
    pathlib.Path
        Written output path.

    """
    expected = expected_columns()
    missing = [c for c in expected if c not in columns]
    if missing:
        raise ValueError(f"Missing required Tractor columns: {missing}")

    import pyarrow as pa
    import pyarrow.parquet as pq

    arrays = {}
    for col in expected:
        arr = columns[col]
        if col == "OBJECT_ID":
            arrays[col] = pa.array(
                np.asarray(arr, dtype=np.int64), type=pa.int64()
            )
        elif col == "TRACTOR_FLAGS":
            arrays[col] = pa.array(
                np.asarray(arr, dtype=np.int32), type=pa.int32()
            )
        elif col.startswith("OK_"):
            arrays[col] = pa.array(
                np.asarray(arr, dtype=bool), type=pa.bool_()
            )
        else:
            arrays[col] = pa.array(
                np.asarray(arr, dtype=np.float32), type=pa.float32()
            )

    table = pa.table(arrays)
    if metadata is not None:
        meta_bytes = {
            b"shapepipe_tractor": json.dumps(metadata, sort_keys=True).encode(
                "utf-8"
            )
        }
        for key, val in metadata.items():
            if key.startswith("ZPCORR_"):
                meta_bytes[key.encode("utf-8")] = str(val).encode("utf-8")
        existing = table.schema.metadata or {}
        table = table.replace_schema_metadata({**existing, **meta_bytes})

    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=str(out_path.parent),
        prefix=f".{out_path.name}.",
        suffix=".tmp",
    )
    os.close(fd)
    try:
        pq.write_table(table, tmp_name, compression="zstd")
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, out_path)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
    return out_path


def read_tractor_parquet(
    path: str | Path,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Read ``tractor_phot-*.parquet`` into ``(columns_dict, metadata)``."""
    import pyarrow.parquet as pq

    table = pq.read_table(path)
    cols = {name: table[name].to_numpy() for name in table.column_names}
    meta: dict[str, Any] = {}
    if table.schema.metadata and b"shapepipe_tractor" in table.schema.metadata:
        meta = json.loads(
            table.schema.metadata[b"shapepipe_tractor"].decode("utf-8")
        )
    return cols, meta
