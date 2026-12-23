"""Unit and parity tests for E2E fusion, Stage 2-5 optimizations, and adaptive CPU/GPU backends."""

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

from shapepipe.modules.frostz_package.frostz import (
    _resolve_backend as resolve_frostz_backend,
)
from shapepipe.modules.frostz_package.frostz import load_bundle
from shapepipe.modules.ngmix_package.ngmix import resolve_ngmix_backend
from shapepipe.modules.psfex_interp_package.detect_kernel import (
    _resolve_detect_backend as resolve_detect_backend,
)
from shapepipe.modules.psfex_interp_package.detect_kernel import (
    detection_image,
)
from shapepipe.modules.sextractor_package import decouple_detection as dd
from shapepipe.modules.sextractor_package import sextractor_script as ss
from shapepipe.modules.tractor_package.tile import calibrate_band
from shapepipe.modules.tractor_package.tractor import (
    _select_backend as resolve_tractor_backend,
)
from shapepipe.modules.vignetmaker_package.vignetmaker import (
    get_stamps,
    register_categories,
    register_categories_batch,
)


def _synthetic_frostz_bundle(tmp_path: Path) -> Path:
    from shapepipe.modules.frostz_package.frostz import BANDS

    n_t = 12
    z_grid = np.expm1(np.arange(np.log(1.005), np.log(3.0), 0.04))
    lam = np.array([0.37, 0.48, 0.64, 0.75, 0.89, 0.87])
    slope = np.linspace(-1.0, 3.0, n_t)
    rest = lam[None, :] / (1.0 + z_grid[:, None])
    step = 1.0 / (1.0 + np.exp(-(rest - 0.4) / 0.01))
    flux = (lam / 0.64) ** slope[:, None] * (0.2 + step[:, None, :])
    b_ln = 0.01 * np.sin(5.0 * z_grid)[:, None] - 0.004 * slope
    prior = dict(
        lnw=np.zeros(n_t),
        pc=np.zeros(2),
        pd=np.array([0.1, -0.1]),
        pal=np.full(2, np.log(2.0)),
        pz0=np.full(2, 0.5),
        pzk=np.full(2, 0.1),
        pdb=np.zeros(2),
    )
    p = tmp_path / "bundle.npz"
    np.savez(
        p,
        bands=np.array(BANDS),
        prior_mix=0.5,
        z_grid=z_grid,
        group=np.arange(n_t) * 2 // n_t,
        flux=flux.astype(np.float32),
        b_ln=b_ln.astype(np.float32),
        v_dcr=(0.0048 + 0.1 * b_ln).astype(np.float32),
        err_scale=np.ones(6),
        err_floor=np.full(6, 0.01),
        **{f"prior{i}_{k}": v for i in (0, 1) for k, v in prior.items()},
    )
    return p


def test_frostz_v2_numba_matches_numpy_exact_parity(tmp_path):
    bp = _synthetic_frostz_bundle(tmp_path)
    bundle = load_bundle(bp)
    rng = np.random.default_rng(42)
    n_obj = 128
    cell = rng.integers(0, bundle.flux.shape[0], size=n_obj)
    scale = rng.uniform(5.0, 500.0, size=n_obj)
    true_f = bundle.flux[cell].astype(np.float64) * scale[:, None]
    sigma = np.maximum(0.05 * true_f, 1.0)
    obs_f = true_f + rng.normal(0.0, sigma)
    obs_iv = 1.0 / (sigma**2)
    obs_iv[::7, 5] = 0.0  # missing z2 band
    obs_f[::7, 5] = np.nan
    obs_iv[0, :] = 0.0  # 0-band invalid row

    cat = {"OBJECT_ID": np.arange(1, n_obj + 1, dtype=np.int64)}
    for bi, b in enumerate(["u", "g", "r", "i", "z", "z2"]):
        ok_b = obs_iv[:, bi] > 0
        err_b = np.where(ok_b, 1.0 / np.sqrt(np.where(ok_b, obs_iv[:, bi], 1.0)), np.nan)
        cat[f"FLUX_{b}"] = obs_f[:, bi].astype(np.float64)
        cat[f"FLUXERR_{b}"] = err_b.astype(np.float64)
        cat[f"FLUX_GAAP_{b}"] = obs_f[:, bi].astype(np.float64)
        cat[f"OK_{b}"] = ok_b

    ref = bundle.fit_catalogue(cat, backend="numpy", n_workers=2)
    nb = bundle.fit_catalogue(cat, backend="numba", n_workers=2)
    nb1 = bundle.fit_catalogue(cat, backend="numba", n_workers=1)

    assert np.array_equal(ref["CHROM_VALID"], nb["CHROM_VALID"])
    assert np.array_equal(ref["NBAND"], nb["NBAND"])
    for col, tol in (
        ("Z_PHOT", 1e-4),
        ("Z_SIGMA", 1e-4),
        ("B_LN", 1e-5),
        ("V_DCR", 1e-6),
        ("CHI2_MIN", 1e-3),
    ):
        m = np.isfinite(ref[col]) & np.isfinite(nb[col])
        assert m.any()
        assert np.max(np.abs(ref[col][m] - nb[col][m])) < tol
        assert np.median(np.abs(ref[col][m] - nb[col][m])) < 1e-6
        assert np.max(np.abs(nb1[col][m] - nb[col][m])) < 1e-7


def test_detect_kernel_per_cell_fft_cpu_parity_and_workers():
    rng = np.random.default_rng(11)
    ny, nx = 256, 256
    img = rng.normal(0.0, 1.0, size=(ny, nx)).astype(np.float32)
    wt = np.ones((ny, nx), dtype=np.float32)
    wt[:8, :] = 0.0
    yy, xx = np.mgrid[-7:8, -7:8]
    stamps = []
    xs_f, ys_f = [], []
    coords = [32.0, 128.0, 224.0]
    for iy, yv in enumerate(coords):
        for ix, xv in enumerate(coords):
            sx = 1.6 + 0.15 * ix
            sy = 1.6 + 0.15 * iy
            k = np.exp(-0.5 * ((xx / sx) ** 2 + (yy / sy) ** 2))
            stamps.append(k / np.sqrt(np.sum(k * k)))
            xs_f.append(xv)
            ys_f.append(yv)
    grid = {
        "psf": np.asarray(stamps, dtype=np.float64),
        "x": np.asarray(xs_f, dtype=np.float64),
        "y": np.asarray(ys_f, dtype=np.float64),
        "n_exp": np.ones(len(stamps), dtype=int),
    }

    d1 = detection_image(img, wt, grid, 15, backend="cpu", n_workers=1)
    d4 = detection_image(img, wt, grid, 15, backend="cpu", n_workers=4)
    assert d1.dtype == np.float32
    assert np.allclose(d1, d4, atol=1e-6, rtol=1e-6)
    assert np.all(np.isfinite(d1))
    assert np.std(d1[20:-20, 20:-20]) > 0.1


def test_decouple_assign_islands_and_fast_island_peaks_match_scipy():
    rng = np.random.default_rng(23)
    ny, nx = 128, 128
    seg = np.zeros((ny, nx), dtype=np.int32)
    seg[20:26, 20:26] = 1
    seg[80:86, 80:86] = 2

    detected = np.zeros((ny, nx), dtype=bool)
    detected[21:25, 21:25] = True  # own (1)
    detected[80:83, 88:91] = True  # near (2, within MIN_SEP=5)
    detected[50:55, 50:55] = True  # new island A
    detected[100:105, 30:35] = True  # new island B

    img = rng.normal(0.0, 1.0, size=(ny, nx)).astype(np.float32)
    img[52, 53] = 15.0
    img[103, 31] = 20.0

    status, islands, new, boxes = dd.assign_islands(seg, detected, return_boxes=True)
    assert status[1] == dd.DET_OWN
    assert status[2] == dd.DET_NEAR
    assert len(new) == 2

    peaks_fast = dd.island_peaks(img, islands, new, boxes=boxes)
    iy_ref, ix_ref = np.array(ndimage.maximum_position(img, islands, new), int).T
    assert np.allclose(np.round(peaks_fast[:, 0]), ix_ref)
    assert np.allclose(np.round(peaks_fast[:, 1]), iy_ref)


def test_fused_seg_vignet_keep_detected_matches_two_step(tmp_path):
    seg = np.zeros((64, 64), dtype=np.int32)
    seg[12:18, 12:18] = 1
    seg[20:26, 20:26] = 2
    seg[40:46, 40:46] = 3
    seg_path = tmp_path / "seg.fits"
    fits.PrimaryHDU(seg).writeto(seg_path)

    n = 3
    cols = [
        fits.Column(name="NUMBER", format="J", array=np.array([1, 2, 3], np.int32)),
        fits.Column(name="X_IMAGE_DBL", format="D", array=np.array([15.0, 23.0, 43.0])),
        fits.Column(name="Y_IMAGE_DBL", format="D", array=np.array([15.0, 23.0, 43.0])),
        fits.Column(
            name="VIGNET",
            format="225E",
            dim="(15,15)",
            array=np.zeros((n, 225), np.float32),
        ),
    ]
    cat_ref = tmp_path / "ref.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")]).writeto(cat_ref)

    status = {1: dd.DET_OWN, 3: dd.DET_NEW}  # drop NUMBER=2
    # Reference 2-step rewrite
    ss.add_seg_vignet(str(cat_ref), str(seg_path))
    dd.keep_detected(str(cat_ref), status)

    # Fused single-pass in-memory
    cat_fused = tmp_path / "fused.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")]).writeto(cat_fused)
    with fits.open(cat_fused) as hdul:
        hdus = [h.copy() for h in hdul]
    hdus = ss.add_seg_vignet_in_memory(hdus, seg, keep_status=status)

    with fits.open(cat_ref) as h_ref:
        d_ref = h_ref["LDAC_OBJECTS"].data
        d_fus = next(h for h in hdus if h.name == "LDAC_OBJECTS").data
        assert list(d_ref.names) == list(d_fus.names)
        for name in d_ref.names:
            assert np.array_equal(d_ref[name], d_fus[name]), f"mismatch in {name}"


def test_vignetmaker_batch_register_and_get_stamps_exact_parity():
    rng = np.random.default_rng(99)
    img = rng.normal(0.0, 1.0, size=(120, 120)).astype(np.float32)
    # Mix interior and boundary positions (rad=5 -> 11x11 stamps)
    pos = np.array([[50.2, 60.7], [3.4, 10.1], [118.8, 117.3], [60.0, 60.0]])
    stamps, int_pos, offsets = get_stamps(img, pos, 5)
    assert stamps.shape == (4, 11, 11)
    # Interior stamp must match direct slice
    r0, c0 = int_pos[0]
    assert np.array_equal(stamps[0], img[r0 - 5 : r0 + 6, c0 - 5 : c0 + 6])

    # WCS identity test for register_categories_batch vs register_categories
    w = WCS(naxis=2)
    w.wcs.crpix = [60.0, 60.0]
    w.wcs.crval = [180.0, 30.0]
    w.wcs.cdelt = [-0.187 / 3600.0, 0.187 / 3600.0]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    seg = np.zeros((120, 120), dtype=np.int32)
    seg[45:56, 55:66] = 10
    seg[56:64, 58:64] = 20
    numbers = np.array([10, 20, 30, 10], dtype=np.int32)

    batch = register_categories_batch(seg, w, w, int_pos, (11, 11), numbers)
    for i, (num, cen) in enumerate(zip(numbers, int_pos)):
        ref = register_categories(seg, w, w, cen, (11, 11), int(num))
        assert set(batch[i].keys()) == set(ref.keys())
        for k in ref:
            assert np.array_equal(batch[i][k], ref[k])


def test_tractor_calibrate_band_inplace_matches_copy():
    rng = np.random.default_rng(5)
    im = rng.normal(10.0, 2.0, size=(64, 64)).astype(np.float32)
    wt = rng.uniform(0.5, 2.0, size=(64, 64)).astype(np.float32)
    good = np.ones((64, 64), dtype=bool)
    im_ref, iv_ref, m_ref = calibrate_band(im, wt, good, cell=32, inplace=False)
    im_c, wt_c = im.copy(), wt.copy()
    im_in, iv_in, m_in = calibrate_band(im_c, wt_c, good, cell=32, inplace=True)
    assert np.array_equal(im_ref, im_in)
    assert np.array_equal(iv_ref, iv_in)
    assert m_ref == m_in


def test_adaptive_backend_resolution_contracts():
    assert resolve_ngmix_backend("cpu") == "numba"
    assert resolve_ngmix_backend("gpu") == "jax"
    assert resolve_ngmix_backend("auto") in ("jax", "numba")
    with pytest.raises(ValueError):
        resolve_ngmix_backend("bogus")

    assert resolve_detect_backend("cpu") == "cpu"
    assert resolve_detect_backend("auto") in ("gpu", "cpu")
    with pytest.raises(ValueError):
        resolve_detect_backend("bogus")

    assert resolve_frostz_backend("cpu") in ("numba", "numpy")
    assert resolve_frostz_backend("auto") in ("gpu", "numba", "numpy")
    with pytest.raises(ValueError):
        resolve_frostz_backend("bogus")

    import importlib.util

    has_jax = importlib.util.find_spec("jax") is not None
    assert resolve_tractor_backend("numpy")[1] == "numpy"
    if has_jax:
        assert resolve_tractor_backend("cpu")[1] == "jax_cpu"
        assert resolve_tractor_backend("auto")[1] in ("jax_gpu", "jax_cpu")
    else:
        assert resolve_tractor_backend("cpu")[1] == "numpy"
        assert resolve_tractor_backend("auto")[1] == "numpy"
    with pytest.raises(ValueError):
        resolve_tractor_backend("bogus")


def test_unified_jax_server_frostz_op_roundtrip(tmp_path):
    """Exercise multi-op server dispatch locally on CPU for op='frostz'."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from shapepipe.modules.jax_psf_package import gpu_server as srv

    bp = _synthetic_frostz_bundle(tmp_path)
    tr_pq = tmp_path / "tractor_phot-001-001.parquet"
    fz_pq = tmp_path / "frostz_sed-001-001.parquet"
    n = 16
    cols = {"OBJECT_ID": np.arange(1, n + 1, dtype=np.int64)}
    for b in ("u", "g", "r", "i", "z", "z2"):
        cols[f"FLUX_{b}"] = np.full(n, 50.0, dtype=np.float64)
        cols[f"FLUXERR_{b}"] = np.full(n, 2.0, dtype=np.float64)
        cols[f"FLUX_GAAP_{b}"] = np.full(n, 50.0, dtype=np.float64)
        cols[f"OK_{b}"] = np.ones(n, dtype=bool)
    pq.write_table(pa.table(cols), tr_pq)

    summary = srv._dispatch_request(
        {
            "op": "frostz",
            "phot_path": str(tr_pq),
            "bundle_path": str(bp),
            "output_path": str(fz_pq),
            "backend": "cpu",
            "n_workers": 2,
        }
    )
    assert summary["status"] == "ok"
    assert summary["n_objects"] == n
    assert fz_pq.is_file()
