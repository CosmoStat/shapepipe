"""FROSTZ PHOTOMETRIC REDSHIFTS.

Template-fit redshifts, and the r-band spectral moments that set a galaxy's
PSF, from the Tractor's six-band fluxes.

Each template has one free amplitude, marginalised analytically. The prior
depends on the r magnitude. All outputs are summaries of the joint posterior
in redshift and template; ``B_LN`` and ``V_DCR`` are its means.
"""

import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

# z is Subaru HSC (WISHES), z2 is Pan-STARRS z.
BANDS = ("u", "g", "r", "i", "z", "z2")

MAG_PIVOT = 22.0
MAG_RANGE = (17.0, 26.5)
MIN_BANDS = 3
ODDS_HALF_WIDTH = 0.06
BATCH = 64


def _log_sum_exp(x, axis):
    peak = x.max(axis=axis, keepdims=True)
    return peak + np.log(np.exp(x - peak).sum(axis=axis, keepdims=True))


class FrostzBundle:
    """Trained frostz weights, as written by ``frostz_package.bundle``."""

    def __init__(self, path):
        with np.load(path) as data:
            if tuple(data["bands"]) != BANDS:
                raise ValueError(f"{path} has bands {data['bands']}")
            self.z_grid = data["z_grid"]
            self.group = data["group"]
            self.flux = data["flux"].reshape(-1, len(BANDS))
            self.b_ln = data["b_ln"].ravel()
            self.v_dcr = data["v_dcr"].ravel()
            self.err_scale = data["err_scale"]
            self.err_floor = data["err_floor"]
            mix = float(data["prior_mix"])
            self.priors = [
                self._prior_terms(
                    {
                        key.split("_", 1)[1]: data[key]
                        for key in data.files
                        if key.startswith(f"prior{i}_")
                    },
                    np.log(weight),
                )
                for i, weight in enumerate((1 - mix, mix))
            ]
        dz = np.gradient(self.z_grid)
        dz[0] /= 2
        dz[-1] /= 2
        self.z_weight = dz

    def _prior_terms(self, par, ln_mix):
        """Add the mixture weight and each template's share of its group."""
        lnw = par["lnw"].astype(float)
        norm = np.array(
            [
                np.logaddexp.reduce(lnw[self.group == g])
                for g in range(len(par["pc"]))
            ]
        )
        return dict(par, ln_member=lnw - norm[self.group] + ln_mix)

    def ln_prior(self, mag):
        """Return ``ln p(z, template | mag)``, ``[n, nz, n_template]``."""
        dm = np.clip(mag, *MAG_RANGE)[:, None] - MAG_PIVOT
        z = self.z_grid[None, :, None]
        total = None
        for par in self.priors:
            ln_group = par["pc"] + par["pd"] * dm
            ln_group = ln_group - _log_sum_exp(ln_group, 1)
            alpha = np.exp(par["pal"])
            beta = alpha * np.exp(par["pdb"])
            z0 = np.logaddexp(0.0, par["pz0"] + par["pzk"] * dm)
            z0 = np.maximum(z0, 0.02)[:, None, :]
            ln_z = alpha * np.log(z) - (z / z0) ** beta
            ln_z = ln_z - _log_sum_exp(
                ln_z + np.log(self.z_weight)[None, :, None], 1
            )
            term = (ln_group[:, None, :] + ln_z)[:, :, self.group]
            term = (term + par["ln_member"]).astype(np.float32)
            total = term if total is None else np.logaddexp(total, term)
        return total

    def ln_likelihood(self, flux, err, ok):
        """Return ``ln p(flux | z, template)`` up to a constant.

        Shape ``[n, nz * n_template]``.
        """
        # Scale each row to O(1) before float32 matmul (the amplitude is
        # marginalised, so any positive per-row factor cancels identically).
        mag_ref = np.where(ok, np.maximum(np.abs(flux), err), 0.0)
        scale = np.maximum(mag_ref.max(axis=1, keepdims=True), 1e-30)
        flux = flux / scale
        err = err / scale

        var = (err * self.err_scale) ** 2
        var = var + (np.maximum(flux, 0) * self.err_floor) ** 2
        ivar = np.where(ok, 1 / np.where(ok, var, 1), 0)
        wf = np.where(ok, flux, 0) * ivar
        chi2_null = (wf * np.where(ok, flux, 0)).sum(1, keepdims=True)

        num = wf.astype(np.float32) @ self.flux.T
        den = ivar.astype(np.float32) @ (self.flux**2).T
        sig_amp = 1 / np.sqrt(np.maximum(den, 1e-30))
        amp = np.maximum(num * sig_amp**2, sig_amp)
        chi2 = chi2_null.astype(np.float32) - 2 * amp * num + amp**2 * den
        return -0.5 * chi2 + np.log(np.clip(sig_amp / amp, 1e-5, 1))

    def _fit_batch(self, flux, err, ok, mag, draw):
        n, nz = len(flux), len(self.z_grid)
        ln_like = self.ln_likelihood(flux, err, ok)
        post = ln_like + self.ln_prior(mag).reshape(n, -1)
        post = np.exp(post - post.max(1, keepdims=True)).reshape(n, nz, -1)
        post = post * self.z_weight[None, :, None].astype(np.float32)
        post = post.reshape(n, -1)
        norm = post.sum(1, dtype=float)

        p_z = post.reshape(n, nz, -1).sum(2, dtype=float) / norm[:, None]
        cdf = np.cumsum(p_z, 1) - 0.5 * p_z
        z16, z50, z84, z_mc = (
            np.array([np.interp(q[i], cdf[i], self.z_grid) for i in range(n)])
            for q in (
                np.full(n, 0.16),
                np.full(n, 0.5),
                np.full(n, 0.84),
                draw,
            )
        )
        mode = self.z_grid[np.argmax(p_z / self.z_weight, 1)][:, None]
        near = np.abs(self.z_grid - mode) <= ODDS_HALF_WIDTH * (1 + mode)
        return dict(
            Z_PHOT=z50,
            Z_MC=z_mc,
            Z_SIGMA=0.5 * (z84 - z16),
            ODDS=(p_z * near).sum(1),
            CHI2_MIN=-2 * ln_like.max(1),
            B_LN=post @ self.b_ln / norm,
            V_DCR=post @ self.v_dcr / norm,
        )

    def fit(self, flux, err, ok, mag, seed=0, n_workers=1):
        """Fit every object; rows with fewer than ``MIN_BANDS`` bands are NaN.

        Parameters
        ----------
        flux, err : numpy.ndarray
            Dereddened fluxes and errors [uJy], ``[n, 6]`` in ``BANDS`` order.
            Only their ratios between bands matter.
        ok : numpy.ndarray
            Usable bands, ``[n, 6]``.
        mag : numpy.ndarray
            Dereddened GAaP r magnitude, for the prior.
        seed : int
            Seed of the random draw ``Z_MC``.
        n_workers : int
            Threads.

        Returns
        -------
        dict of str to numpy.ndarray
            The ``frostz_sed`` columns apart from ``OBJECT_ID``.

        """
        ok = ok & np.isfinite(flux) & np.isfinite(err) & (err > 0)
        n_band = ok.sum(1)
        draw = np.random.default_rng(seed).random(len(flux))
        rows = np.flatnonzero((n_band >= MIN_BANDS) & np.isfinite(mag))
        parts = np.array_split(rows, max(1, -(-len(rows) // BATCH)))

        def run(i):
            return self._fit_batch(flux[i], err[i], ok[i], mag[i], draw[i])

        names = (
            "Z_PHOT",
            "Z_MC",
            "Z_SIGMA",
            "ODDS",
            "CHI2_MIN",
            "B_LN",
            "V_DCR",
        )
        out = {k: np.full(len(flux), np.nan, np.float32) for k in names}
        if len(rows):
            with ThreadPoolExecutor(n_workers) as pool:
                for i, res in zip(parts, pool.map(run, parts)):
                    for name in names:
                        out[name][i] = res[name]
        out["NBAND"] = n_band.astype(np.int8)
        out["CHROM_VALID"] = np.isfinite(out["B_LN"]) & np.isfinite(
            out["V_DCR"]
        )
        return out


def object_ids(cat, tile_token):
    """Return the ``OBJECT_ID`` of every row of a tile catalogue.

    Built from the tile and ``NUMBER`` where the catalogue has no such column.
    """
    if "OBJECT_ID" in cat.dtype.names:
        return np.asarray(cat["OBJECT_ID"], np.int64)
    ra, dec = (int(x) for x in re.findall(r"\d+", str(tile_token))[-2:])
    number = np.asarray(cat["NUMBER"], np.int64)
    return 10**12 + (ra * 1000 + dec) * 10**6 + number


def load_frostz_sed(path, cat, tile_token):
    """Read the spectral moments of a tile, row for row with its catalogue.

    Returns
    -------
    dict of str to numpy.ndarray
        ``b_ln``, ``v_dcr_45`` and ``valid``.

    """
    import pyarrow.parquet as pq

    sed = pq.read_table(
        path, columns=["OBJECT_ID", "B_LN", "V_DCR", "CHROM_VALID"]
    )
    if not np.array_equal(
        sed["OBJECT_ID"].to_numpy(), object_ids(cat, tile_token)
    ):
        raise ValueError(f"{path} does not hold the objects of {tile_token}")
    return dict(
        b_ln=sed["B_LN"].to_numpy(),
        v_dcr_45=sed["V_DCR"].to_numpy(),
        valid=sed["CHROM_VALID"].to_numpy(),
    )


class FrostzPhotoz:
    """Read ``tractor_phot``, fit it, and write ``frostz_sed`` row for row."""

    def __init__(self, phot_path, bundle_path, output_path, n_workers=1):
        self._phot_path = phot_path
        self._bundle_path = bundle_path
        self._output_path = Path(output_path)
        self._n_workers = n_workers

    @staticmethod
    def prior_magnitude(cat):
        """Return the dereddened GAaP magnitude in r, else i, else g.

        The prior was trained on GAaP magnitudes. The likelihood sees only
        flux ratios, so this is the one place the flux scale enters.
        """
        mag = np.full(len(cat["OBJECT_ID"]), np.nan)
        for band in ("r", "i", "g"):
            flux = cat[f"FLUX_GAAP_{band}"].astype(float)
            use = np.isnan(mag) & cat[f"OK_{band}"] & (flux > 0)
            mag[use] = 23.9 - 2.5 * np.log10(flux[use])
        return mag

    def process(self):
        """Run the module."""
        import pyarrow as pa
        import pyarrow.parquet as pq

        table = pq.read_table(self._phot_path)
        cat = {name: table[name].to_numpy() for name in table.column_names}
        object_id = cat["OBJECT_ID"]

        def stack(prefix):
            return np.stack([cat[f"{prefix}_{b}"] for b in BANDS], axis=1)

        res = FrostzBundle(self._bundle_path).fit(
            stack("FLUX").astype(float),
            stack("FLUXERR").astype(float),
            stack("OK").astype(bool),
            self.prior_magnitude(cat),
            seed=int(object_id[0]) if len(object_id) else 0,
            n_workers=self._n_workers,
        )
        pq.write_table(
            pa.table({"OBJECT_ID": object_id, **res}), self._output_path
        )
        return res
