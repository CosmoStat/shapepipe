"""FROSTZ PHOTOMETRIC REDSHIFTS.

Template-fit redshifts, and the spectral moments in r, Subaru g, and Subaru z
that set a galaxy's PSF, from six-band photometry.

The fit itself is the ``frostz`` package
(https://github.com/calumhrmurray/frostz). This module holds what is
ShapePipe's: the bands, the r magnitude its prior takes, the columns read and
written, the choice of engine, and the moments. ``B_LN``, ``V_DCR``,
``B_LN_HSC_G`` and ``B_LN_HSC_Z`` are means over the joint posterior in
redshift and template, for the dereddened galaxy above the Milky Way, except
that :meth:`FrostzBundle.fit_catalogue` optionally replaces ``B_LN`` and
``V_DCR`` on ``{u, r}``-only ``shape_weighted`` objects via ``ur_moments_fn``.
"""

from __future__ import annotations

import dataclasses
import os
import re
from pathlib import Path
from typing import Callable

import frostz
import numpy as np

from ._runtime import jax_gpu_visible, start_jax_on_cpu

# z is Subaru HSC (WISHES), z2 is Pan-STARRS z.
BANDS = ("u", "g", "r", "i", "z", "z2")
BACKENDS = ("auto", "gpu", "cpu", "jax", "numba", "numpy")
FLUX_MODES = ("shape_weighted", "tractor", "gaap")

# The spectral moments that a fit averages over the posterior: output column, and
# name in the weights. Weights without one give NaN.
MOMENTS = {
    "B_LN": "b_ln",
    "V_DCR": "v_dcr",
    "B_LN_HSC_G": "b_ln_hsc_g",
    "B_LN_HSC_Z": "b_ln_hsc_z",
}
SUMMARIES = ("Z_PHOT", "Z_MC", "Z_SIGMA", "ODDS", "CHI2_MIN")

MAG_RANGE = (17.0, 26.5)
MIN_BANDS = 2
ODDS_HALF_WIDTH = 0.06

_BUNDLE_CACHE: dict[str, FrostzBundle] = {}


def _has_jax_gpu() -> bool:
    if not jax_gpu_visible():
        return False
    try:
        os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        import jax

        return any(d.platform == "gpu" for d in jax.devices())
    except Exception:
        return False


def _has_numba() -> bool:
    try:
        import numba  # noqa: F401

        return True
    except Exception:
        return False


def _resolve_backend(backend: str) -> str:
    mode = str(backend or "auto").strip().lower()
    if mode not in BACKENDS:
        raise ValueError(
            f"Unknown frostz backend {backend!r}; expected one of {BACKENDS}"
        )
    if mode == "auto":
        if _has_jax_gpu():
            return "gpu"
        if _has_numba():
            return "numba"
        return "numpy"
    if mode == "gpu":
        if not _has_jax_gpu():
            raise RuntimeError(
                "frostz backend='gpu' requested, but no JAX GPU device is visible"
            )
        return "gpu"
    if mode == "cpu":
        return "numba" if _has_numba() else "numpy"
    return mode


def load_bundle(path: str | Path) -> FrostzBundle:
    """Return a process-cached :class:`FrostzBundle` for ``path``."""
    key = str(Path(path).resolve())
    bundle = _BUNDLE_CACHE.get(key)
    if bundle is None:
        bundle = FrostzBundle(path)
        _BUNDLE_CACHE[key] = bundle
    return bundle


class FrostzBundle:
    """Trained frostz weights, and the fit of ShapePipe's six bands with them.

    ``model`` is the :class:`frostz.ModelGrid` the file holds.
    """

    def __init__(self, path):
        self.path = str(path)
        self.model = frostz.ModelGrid.load(path)
        if self.model.names != BANDS:
            raise ValueError(f"{path} has bands {self.model.names}")
        if "b_ln_hsc_z" not in self.model.averages:
            from ._hsc_z_moment_fsps512 import fsps512_hsc_z_moment

            arr = fsps512_hsc_z_moment(
                self.model.z_grid, self.model.n_templates
            )
            if arr is not None:
                self.model = dataclasses.replace(
                    self.model,
                    averages={**self.model.averages, "b_ln_hsc_z": arr},
                )

    def fit(
        self,
        flux,
        err,
        ok,
        mag,
        seed=0,
        n_workers=1,
        backend="auto",
        min_bands=MIN_BANDS,
    ):
        """Fit every object; rows with fewer than ``min_bands`` bands are NaN.

        Parameters
        ----------
        flux, err : numpy.ndarray
            Dereddened fluxes and errors [uJy], ``[n, 6]`` in ``BANDS`` order.
            Only their ratios between bands matter.
        ok : numpy.ndarray
            Usable bands, ``[n, 6]``.
        mag : numpy.ndarray
            Dereddened aperture r magnitude, for the prior.
        seed : int
            Seed of the random draw ``Z_MC``.
        n_workers : int
            CPU threads of the ``numba`` engine.
        backend : {'auto', 'gpu', 'cpu', 'jax', 'numba', 'numpy'}
            Compute backend (default ``'auto'``).
        min_bands : int
            Minimum usable bands required to measure a colour (default 2).
            Single-band (r-only) rows stay NaN with ``CHROM_VALID = False``.

        Returns
        -------
        dict of str to numpy.ndarray
            The ``frostz_sed`` columns apart from ``OBJECT_ID``.

        """
        # Double precision, as the square of an error can leave float32's range.
        flux, err = np.asarray(flux, dtype=float), np.asarray(err, dtype=float)
        ok = np.asarray(ok, dtype=bool) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
        mag = np.asarray(mag, dtype=float)
        jax_srv = os.environ.get("SP_JAX_SERVER", "").strip()
        mode = str(backend or "auto").strip().lower()
        if (
            jax_srv
            and os.environ.get("SP_IN_JAX_SERVER") != "1"
            and mode in ("auto", "gpu", "jax")
            and len(flux) > 0
        ):
            from shapepipe.modules.jax_psf_package import gpu_server
            from shapepipe.modules.ngmix_package.gpu_server import (
                _put_shm, _take_shm, _unlink,
            )

            sock = gpu_server._choose_socket(jax_srv)
            shm_dir = gpu_server.shm_dir_for(sock)
            in_shm = _put_shm(shm_dir, {"flux": flux, "err": err, "ok": ok, "mag": mag})
            try:
                resp = gpu_server.submit_to_server(
                    sock,
                    {
                        "op": "frostz",
                        "bundle_path": self.path,
                        "in_shm": list(in_shm),
                        "shm_dir": shm_dir,
                        "seed": int(seed),
                        "n_workers": int(n_workers),
                        "backend": backend,
                        "min_bands": int(min_bands),
                    },
                )
            except BaseException:
                _unlink(in_shm[0])
                raise
            return _take_shm(*resp["out_shm"])
        engine = _resolve_backend(backend)
        if engine in ("gpu", "jax"):
            engine = "jax"
            if not jax_gpu_visible():
                start_jax_on_cpu()
        post = frostz.fit(
            flux,
            err**2,
            self.model,
            mag=mag,
            ok=ok,
            engine=engine,
            threads=max(1, int(n_workers)),
            summary="grid",
            edge="none",
            odds_window=ODDS_HALF_WIDTH,
            min_channels=int(min_bands),
            seed=seed,
            keep_pdf=False,
        )
        missing = np.full(len(flux), np.nan)
        out = dict(
            Z_PHOT=post.z50,
            Z_MC=post.z_draw,
            Z_SIGMA=0.5 * (post.z84 - post.z16),
            ODDS=post.odds,
            CHI2_MIN=post.chi2_min,
            **{
                col: post.averages.get(name, missing)
                for col, name in MOMENTS.items()
            },
        )
        out = {col: x.astype(np.float32) for col, x in out.items()}
        out["NBAND"] = ok.sum(1).astype(np.int8)
        out["CHROM_VALID"] = np.isfinite(out["B_LN"]) & np.isfinite(
            out["V_DCR"]
        )
        return out

    def fit_catalogue(
        self,
        cat: dict[str, np.ndarray],
        output_path: str | Path | None = None,
        n_workers: int = 1,
        backend: str = "auto",
        flux_mode: str = "shape_weighted",
        min_bands: int = MIN_BANDS,
        mag_r_dered: np.ndarray | None = None,
        metadata: dict | None = None,
        ur_moments_fn: (
            Callable[
                [np.ndarray, np.ndarray, np.ndarray],
                tuple[np.ndarray, np.ndarray],
            ]
            | None
        ) = None,
    ) -> dict[str, np.ndarray]:
        """Fit an in-memory photometry dict and optionally write Parquet.

        When ``flux_mode="shape_weighted"`` and both ``mag_r_dered`` and
        ``ur_moments_fn`` are provided, valid objects with only ``u`` and
        ``r`` usable receive ``B_LN`` and ``V_DCR`` from
        ``ur_moments_fn(mag_r_dered, flux_u, flux_r)``, while retaining
        ``frostz`` redshift columns, ``B_LN_HSC_G`` and ``B_LN_HSC_Z``.
        """
        mode = str(flux_mode).strip().lower()
        if mode not in FLUX_MODES:
            raise ValueError(
                f"Unknown flux_mode={flux_mode!r}; expected one of {FLUX_MODES}"
            )
        if mode == "shape_weighted":
            if any(f"FLUX_SW_{b}" in cat for b in BANDS):
                f_pref, e_pref = "FLUX_SW", "FLUXERR_SW"
            else:
                f_pref, e_pref = "FLUX", "FLUXERR"
        elif mode == "gaap":
            f_pref, e_pref = "FLUX_GAAP", "FLUXERR_GAAP"
        else:
            f_pref, e_pref = "FLUX", "FLUXERR"

        object_id = np.asarray(cat["OBJECT_ID"], dtype=np.int64)

        def stack(prefix):
            return np.stack([cat[f"{prefix}_{b}"] for b in BANDS], axis=1)

        f_mat = stack(f_pref).astype(float)
        e_mat = stack(e_pref).astype(float)
        ok_mat = stack("OK").astype(bool)

        res = self.fit(
            f_mat,
            e_mat,
            ok_mat,
            prior_magnitude(cat),
            seed=int(object_id[0]) if len(object_id) else 0,
            n_workers=n_workers,
            backend=backend,
            min_bands=int(min_bands),
        )

        # Valid shape-weighted objects observed only in u and r can take
        # r-band PSF spectral moments from a caller-supplied 2D (r_0, u - r)
        # table instead of 2-band template fitting, preserving CHROM_VALID.
        if (
            int(min_bands) <= 2
            and mode == "shape_weighted"
            and mag_r_dered is not None
            and ur_moments_fn is not None
        ):
            usable = ok_mat & np.isfinite(f_mat) & np.isfinite(e_mat) & (e_mat > 0.0)
            ur_only = (
                usable[:, 0]
                & usable[:, 2]
                & (~np.any(usable[:, (1, 3, 4, 5)], axis=1))
                & np.isfinite(res["B_LN"])
                & np.isfinite(res["V_DCR"])
            )
            if np.any(ur_only):
                mr = np.asarray(mag_r_dered, dtype=np.float64)[ur_only]
                b_ur, v_ur = ur_moments_fn(
                    mr, f_mat[ur_only, 0], f_mat[ur_only, 2]
                )
                res["B_LN"][ur_only] = b_ur.astype(res["B_LN"].dtype)
                res["V_DCR"][ur_only] = v_ur.astype(res["V_DCR"].dtype)

        if output_path is not None:
            import pyarrow as pa
            import pyarrow.parquet as pq

            out_p = Path(output_path)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            tbl = pa.table({"OBJECT_ID": object_id, **res})
            if metadata:
                meta = dict(tbl.schema.metadata or {})
                for k, v in metadata.items():
                    meta[str(k).encode("utf-8")] = str(v).encode("utf-8")
                tbl = tbl.replace_schema_metadata(meta)
            pq.write_table(tbl, out_p)
        return res


def prior_magnitude(cat):
    """Return the dereddened aperture magnitude in r, else i, else g.

    The prior was trained on GAaP magnitudes. The likelihood sees only
    flux ratios, so this is the one place the flux scale enters.
    """
    mag = np.full(len(cat["OBJECT_ID"]), np.nan)
    for band in ("r", "i", "g"):
        for prefix in ("FLUX_GAAP", "FLUX_SW", "FLUX"):
            key = f"{prefix}_{band}"
            if key not in cat:
                continue
            flux = cat[key].astype(float)
            use = np.isnan(mag) & cat[f"OK_{band}"] & (flux > 0)
            mag[use] = 23.9 - 2.5 * np.log10(flux[use])
    return mag


def object_ids(cat, tile_token):
    """Return the ``OBJECT_ID`` of every row of a tile catalogue.

    ``cat`` is a structured array or a dict of columns. Built from the tile and
    ``NUMBER`` where the catalogue has no such column.
    """
    names = cat if isinstance(cat, dict) else cat.dtype.names
    if "OBJECT_ID" in names:
        return np.asarray(cat["OBJECT_ID"], np.int64)
    ra, dec = (int(x) for x in re.findall(r"\d+", str(tile_token))[-2:])
    number = np.asarray(cat["NUMBER"], np.int64)
    return 10**12 + (ra * 1000 + dec) * 10**6 + number


def load_frostz_sed(path, cat, tile_token):
    """Read the spectral moments of a tile, row for row with its catalogue.

    Returns
    -------
    dict of str to numpy.ndarray
        ``b_ln``, ``v_dcr_45``, ``b_ln_hsc_g``, ``b_ln_hsc_z`` and ``valid``.

    """
    import pyarrow.parquet as pq

    available = set(pq.read_schema(path).names)
    cols = ["OBJECT_ID", *(c for c in MOMENTS if c in available), "CHROM_VALID"]
    sed = pq.read_table(path, columns=cols)
    if not np.array_equal(
        sed["OBJECT_ID"].to_numpy(), object_ids(cat, tile_token)
    ):
        raise ValueError(f"{path} does not hold the objects of {tile_token}")
    n_row = len(sed)
    return dict(
        b_ln=sed["B_LN"].to_numpy(),
        v_dcr_45=sed["V_DCR"].to_numpy(),
        b_ln_hsc_g=(
            sed["B_LN_HSC_G"].to_numpy()
            if "B_LN_HSC_G" in available
            else np.full(n_row, np.nan, dtype=np.float32)
        ),
        b_ln_hsc_z=(
            sed["B_LN_HSC_Z"].to_numpy()
            if "B_LN_HSC_Z" in available
            else np.full(n_row, np.nan, dtype=np.float32)
        ),
        valid=sed["CHROM_VALID"].to_numpy(),
    )
