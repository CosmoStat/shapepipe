"""APERTURE PHOTOMETRY OF A SHAPE CATALOGUE.

Measures every row of a catalogue with per-image detection on each
metacalibrated image's own terms: u, g, i and z on the tile's coadds, r from
the shape fit's pixels.

The r coadd holds the photons the shapes are made of. An aperture sheared the
opposite way would shear its noise as well, which the real sky does not do, and
the shapes carry the same noise: bins cut on such an r get a false response as
large as the one of bins made once on the tile. Metacalibration cancels this in
its own images with added noise, so r is the light in the aperture summed on
the metacalibrated epochs that the row's shape is fitted on
(:mod:`shapepipe.modules.ngmix_package.aperture`), and so is Subaru's g or z
for the rows whose shape was fitted in it too, but for those whose epoch gives
no flux: they take the coadd's. Noise in the other bands is independent of the
shapes.
"""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import pickle
import tempfile

import numpy as np

from shapepipe.modules.frostz_package import load_bundle
from shapepipe.modules.ngmix_package.aperture import SIGMA
from shapepipe.modules.ngmix_package.batches import TYPES, shear_matrices
from shapepipe.modules.tractor_package import gaia_zp, tile
from shapepipe.modules.tractor_package.calibration import counts_to_ujy_factor
from shapepipe.modules.tractor_package.constants import (
    AB_UJY_ZP,
    BANDS,
    EXT_COEFF,
)

from . import apertures

# A band is measured where at most this share of a point source's light falls
# on missing pixels. The flux is scaled up as a point source's; for an extended
# galaxy with its core missing that is too much, by up to 0.1 mag at this share.
MAX_MISSING = 0.15

# Other rows detected on the same metacalibrated image within this distance
# [arcsec] in its sheared metric have their PSF-fitted light subtracted before
# the aperture is summed.
NEIGHBOR_RADIUS = 3.5

# A Subaru coadd's scale comes from rows above this S/N, and from no fewer.
SCALE_SNR = 30
SCALE_MIN_ROWS = 20


def metacal_flux(cat, name, band="r"):
    """Flux and variance [counts] in the aperture on the metacalibrated
    epochs of each row's fit, in r or in a Subaru band of a joint fit; NaN for
    a source without a fit and where no epoch gives it."""
    suffix = "" if band == "r" else f"_{band.upper()}"
    return (
        cat[f"NGMIX_FLUX_AP{suffix}_{name}"],
        cat[f"NGMIX_FLUX_AP_ERR{suffix}_{name}"] ** 2,
    )


def coadd_scale(epochs, coadd):
    """What brings a coadd's fluxes onto the scale of the metacalibrated epochs':
    the median ratio over the rows bright in both, 1 where they are too few.

    The fit's pixels are divided by the light that a star has beyond its PSF,
    and the coadd's fluxes are multiplied by it, so that one zero point holds
    for both only after this. ``epochs`` and ``coadd`` are the ``(flux,
    variance)`` of the unsheared image."""
    bright = np.all(
        [flux > SCALE_SNR * np.sqrt(var) for flux, var in (epochs, coadd)], axis=0
    )
    if bright.sum() < SCALE_MIN_ROWS:
        return 1.0
    return np.median(epochs[0][bright] / coadd[0][bright])


def measure(
    cat, prepared, bundle_path, n_workers=1, gaia_cat=None, frostz_backend="auto",
):
    """Photometry and photo-z of one tile's rows on their five images.

    Parameters
    ----------
    cat : dict
        The columns of a final catalogue made with per-image detection, with
        Tractor's ``EXTINCTION_<band>``.
    prepared : path-like
        The directory of :func:`.tractor.save_bands`. A band it lacks is NaN,
        and the photo-z use the others.
    bundle_path : path-like
        The frostz weights.
    n_workers : int
        Threads for the bands and the photo-z.
    gaia_cat : path-like, optional
        Binary Gaia star catalogue for aperture zero-point calibration.
    frostz_backend : str
        Compute backend for ``frostz`` (default ``"auto"``). When
        ``SP_JAX_SERVER`` is set and ``frostz_backend`` allows GPU/JAX, the
        photo-z fit is dispatched to the persistent JAX GPU server.

    Returns
    -------
    dict
        The columns ``FLUX_AP_<band>_<TYPE>``, ``FLUXERR_AP_<band>_<TYPE>``
        and ``Z_PHOT_<TYPE>``.
    """
    prepared = Path(prepared)
    coadds = pickle.loads((prepared / "bands.pkl").read_bytes())
    n = len(cat["NUMBER"])

    def one_band(band):
        if band == "r":
            measured = [metacal_flux(cat, name.upper()) for name in TYPES]
        elif band in coadds["psf"]:
            measured = list(measure_band(band, cat, prepared, coadds))
        else:
            measured = [np.full((2, n), np.nan)] * len(TYPES)
        if f"NGMIX_HSC_{band.upper()}_NOSHEAR" in cat:
            fitted = [metacal_flux(cat, name.upper(), band) for name in TYPES]
            to_epochs = coadd_scale(fitted[0], measured[0])
            measured = [
                np.where(
                    np.isfinite(epochs[0]), epochs,
                    (coadd[0] * to_epochs, coadd[1] * to_epochs**2),
                )
                for epochs, coadd in zip(fitted, measured)
            ]
        flux, var = np.moveaxis(np.array(measured), 1, 0)
        scale = counts_to_ujy_factor(band, cat[f"EXTINCTION_{band}"])
        return flux * scale, np.sqrt(var) * scale

    with ThreadPoolExecutor(max_workers=n_workers) as pool:
        flux, err = (
            np.stack(a, axis=-1) for a in zip(*pool.map(one_band, BANDS))
        )

    if gaia_cat and "STAR_FLAG" in cat and "XWIN_WORLD" in cat and "YWIN_WORLD" in cat:
        star_sel = np.asarray(cat["STAR_FLAG"], dtype=bool).copy()
        if "OBJECT_ID" in cat and "TILE_OBJECT_DIST" in cat:
            oid = np.asarray(cat["OBJECT_ID"])
            dist = np.asarray(cat["TILE_OBJECT_DIST"], dtype=np.float64)
            order = np.lexsort((dist, oid))
            oid_s = oid[order]
            keep_dedup = np.zeros(n, dtype=bool)
            if n > 0:
                first = np.empty(n, dtype=bool)
                first[0] = True
                first[1:] = oid_s[1:] != oid_s[:-1]
                keep_dedup[order[first]] = True
            star_sel &= keep_dedup & (dist < 0.5)
        if "FLAGS" in cat:
            star_sel &= (np.asarray(cat["FLAGS"]) & 4) == 0
        if "MASK_NATIVE" in cat:
            star_sel &= (np.asarray(cat["MASK_NATIVE"]) & (1 | 2 | 8)) == 0
        if "TRACTOR_FLAGS" in cat:
            star_sel &= (np.asarray(cat["TRACTOR_FLAGS"]) & (1 | 8)) == 0

        fl_by_b, er_by_b, ok_by_b = {}, {}, {}
        for k, band in enumerate(BANDS):
            fl_by_b[band] = flux[0, :, k]
            er_by_b[band] = err[0, :, k]
            ok_b = np.isfinite(flux[0, :, k]) & (flux[0, :, k] > 0.0)
            if f"FRACMASKED_{band}" in cat:
                ok_b &= np.asarray(cat[f"FRACMASKED_{band}"]) < 0.2
            if f"FRACFLUX_{band}" in cat:
                ok_b &= np.asarray(cat[f"FRACFLUX_{band}"]) < 0.2
            ok_by_b[band] = ok_b

        ebv = np.asarray(cat["EXTINCTION_r"], dtype=np.float64) / EXT_COEFF["r"]
        gaia_fac, _ = gaia_zp.calibrate_gaia_zeropoints(
            cat["XWIN_WORLD"], cat["YWIN_WORLD"],
            fl_by_b, er_by_b, ok_by_b, star_sel, ebv,
            gaia_cat=gaia_cat,
        )
        for k, band in enumerate(BANDS):
            fac = gaia_fac[band]
            if fac != 1.0:
                flux[:, :, k] *= fac
                err[:, :, k] *= fac

    r_idx = BANDS.index("r")
    mag = AB_UJY_ZP - 2.5 * np.log10(np.maximum(flux[:, :, r_idx], 1e-9))

    jax_srv = os.environ.get("SP_JAX_SERVER", "").strip()
    if jax_srv and str(frostz_backend).strip().lower() in ("auto", "gpu", "jax"):
        from shapepipe.modules.jax_psf_package.gpu_server import (
            _choose_socket,
            submit_to_server,
        )

        with tempfile.TemporaryDirectory(dir="/dev/shm", prefix="sp-frostz-") as tmpdir:
            in_path = Path(tmpdir) / "in.npz"
            out_path = Path(tmpdir) / "out.npy"
            np.savez(in_path, flux=flux, err=err, mag=mag)
            submit_to_server(
                _choose_socket(jax_srv),
                {
                    "op": "frostz",
                    "bundle_path": str(bundle_path),
                    "input_path": str(in_path),
                    "output_path": str(out_path),
                    "backend": frostz_backend,
                    "n_workers": n_workers,
                },
            )
            z_phot = np.load(out_path)
    else:
        bundle = load_bundle(bundle_path)
        z_phot = [
            bundle.fit(
                flux[t], err[t], np.isfinite(flux[t]), mag[t],
                n_workers=n_workers, backend=frostz_backend,
            )["Z_PHOT"]
            for t in range(len(TYPES))
        ]

    out = {}
    for t, name in enumerate(TYPES):
        name = name.upper()
        out[f"Z_PHOT_{name}"] = z_phot[t]
        for k, band in enumerate(BANDS):
            out[f"FLUX_AP_{band}_{name}"] = flux[t, :, k].astype("f4")
            out[f"FLUXERR_AP_{band}_{name}"] = err[t, :, k].astype("f4")
    return out


def measure_band(band, cat, prepared, coadds):
    """Yield each image's fluxes and variances [counts] on one coadd."""
    image, ivar = (
        np.load(prepared / f"{band}_{plane}.npy", mmap_mode="r")
        for plane in ("image", "ivar")
    )
    psf_k = apertures.psf_transforms(coadds["psf"][band])
    wings = coadds["wings"][band]
    pix_scale = tile.pixel_scale_arcsec(coadds["header"])
    n = len(cat["NUMBER"])
    # GalSim's u grows to the west as x does, v to the north as y does.
    for name, shear in zip(TYPES, shear_matrices()):
        name = name.upper()
        flux, var = np.full((2, n), np.nan)
        rows = np.flatnonzero(cat[f"NGMIX_DETECTED_{name}"] == 1)
        x, y = tile.pixel_xy(
            coadds["header"],
            cat[f"NGMIX_RA_{name}"][rows],
            cat[f"NGMIX_DEC_{name}"][rows],
        )
        weight_k = apertures.weight_transforms(
            psf_k, (SIGMA / pix_scale) ** 2 * np.linalg.inv(shear.T @ shear)
        )
        f, v, missing = apertures.aperture_fluxes(
            image, ivar, x, y, tile.cell_index(x, y, image.shape, coadds["cells"][band]),
            psf_k, weight_k,
            neighbor_radius=NEIGHBOR_RADIUS / pix_scale,
            shear=shear,
            max_missing=MAX_MISSING,
        )
        seen = np.where(missing <= MAX_MISSING, 1 - missing, np.nan)
        flux[rows], var[rows] = f / seen, v / seen**2
        yield flux * wings, var * wings**2
