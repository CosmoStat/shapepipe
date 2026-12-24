"""Parity and regression tests for self-contained ShapePipe optimizations."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from sqlitedict import SqliteDict

from shapepipe.modules.ngmix_package.ngmix import (
    get_galsim_jacobian,
    uberseg_mask,
)
from shapepipe.modules.psfex_interp_package.psfex_interp import (
    _compute_psf_shapes_batch,
    _hsm_row,
    _resample_matrix,
    local_wcs_list,
    native_psf_stamps,
)
from shapepipe.modules.tractor_package import tile as tractor_tile
from shapepipe.modules.vignetmaker_package.vignetmaker import (
    get_stamps,
    register_categories,
    register_categories_batch,
)
from shapepipe.pipeline.sqlite_store import (
    ImmutableSqliteDict,
    write_sqlitedict,
)


def _tan_wcs(crval=(180.0, 30.0), crpix=(1000.0, 2000.0), scale=0.1857, rot_deg=0.5):
    th = np.deg2rad(rot_deg)
    cd = (scale / 3600.0) * np.array(
        [[-np.cos(th), np.sin(th)], [np.sin(th), np.cos(th)]]
    )
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = list(crval)
    w.wcs.crpix = list(crpix)
    w.wcs.cd = cd
    return w


def test_write_sqlitedict_roundtrip(tmp_path):
    p = tmp_path / "store.sqlite"
    payload = {
        1: {"exp-0": {"VIGNET": np.arange(9, dtype=np.float32).reshape(3, 3)}},
        2: "empty",
        42: {"nested": np.array([1.0, 2.5], dtype=np.float64)},
    }
    write_sqlitedict(p, payload, batch_size=2)

    with SqliteDict(str(p)) as sd:
        assert set(sd.keys()) == {"1", "2", "42"}
        assert sd["2"] == "empty"
        np.testing.assert_array_equal(
            sd["1"]["exp-0"]["VIGNET"], payload[1]["exp-0"]["VIGNET"]
        )
        np.testing.assert_array_equal(sd["42"]["nested"], payload[42]["nested"])

    with ImmutableSqliteDict(p) as im:
        assert set(im.keys()) == {"1", "2", "42"}
        assert im["2"] == "empty"
        np.testing.assert_array_equal(
            im["1"]["exp-0"]["VIGNET"], payload[1]["exp-0"]["VIGNET"]
        )


def test_tractor_mesh_stats_parity():
    rng = np.random.default_rng(42)
    img = rng.normal(1.5, 2.3, size=(400, 400)).astype(np.float32)
    # Inject bright outlier sources and NaNs
    img[10:20, 10:20] += 500.0
    img[50, 50] = np.nan
    good = np.ones((400, 400), dtype=bool)
    good[:200, :200] = False  # Sparse / empty cell edge case
    good[210:220, 210:220] = False

    med_fast, sig_fast = tractor_tile.mesh_stats(img, good, cell=100, nsig=3.0, iters=3)

    # Exact NumPy reference
    c_eff, step = 100, 2
    ny, nx, c_sub = 4, 4, 50
    arr = (
        img[: ny * c_eff : step, : nx * c_eff : step]
        .reshape(ny, c_sub, nx, c_sub)
        .transpose(0, 2, 1, 3)
        .reshape(ny, nx, c_sub * c_sub)
    )
    msk = (
        good[: ny * c_eff : step, : nx * c_eff : step]
        .reshape(ny, c_sub, nx, c_sub)
        .transpose(0, 2, 1, 3)
        .reshape(ny, nx, c_sub * c_sub)
    )
    arr = np.where(msk, arr, np.nan)
    med_ref = np.nanmedian(arr, axis=-1)
    sig_ref = 1.4826 * np.nanmedian(np.abs(arr - med_ref[..., None]), axis=-1)
    for _ in range(3):
        arr = np.where(
            np.abs(arr - med_ref[..., None]) < 3.0 * sig_ref[..., None],
            arr,
            np.nan,
        )
        med_ref = np.nanmedian(arr, axis=-1)
        sig_ref = 1.4826 * np.nanmedian(np.abs(arr - med_ref[..., None]), axis=-1)
    few = np.isfinite(arr).sum(axis=-1) < 0.2 * c_sub * c_sub
    med_ref[few] = np.nan
    sig_ref[few] = np.nan

    np.testing.assert_allclose(med_fast, med_ref, rtol=1e-6, atol=1e-6, equal_nan=True)
    np.testing.assert_allclose(sig_fast, sig_ref, rtol=1e-6, atol=1e-6, equal_nan=True)


def test_tractor_find_band_files_prefers_uncompressed_r_weight(tmp_path, monkeypatch):
    tile_dir = tmp_path / "tiles"
    tile_dir.mkdir()
    img = tile_dir / "CFIS.254.289.r.fits"
    img.write_bytes(b"img")
    fz_wt = tile_dir / "CFIS.254.289.r.weight.fits.fz"
    fz_wt.write_bytes(b"fz")

    sp_run = tmp_path / "run"
    uncomp = (
        sp_run
        / "output"
        / "run_sp_tile_Uz"
        / "uncompress_fits_runner"
        / "output"
        / "CFIS_weight-254-289.fits"
    )
    uncomp.parent.mkdir(parents=True)
    uncomp.write_bytes(b"wt")

    monkeypatch.setenv("SP_RUN", str(sp_run))
    got_img, got_wt, got_kind = tractor_tile.find_band_files(
        "254.289", "r", [tile_dir]
    )
    assert got_img == img
    assert got_wt == uncomp
    assert got_kind == "megapipe"

    # Explicit sp_run works even when SP_RUN is unset (persistent GPU server).
    monkeypatch.delenv("SP_RUN", raising=False)
    got_img2, got_wt2, _ = tractor_tile.find_band_files(
        "254.289", "r", [tile_dir], sp_run=sp_run
    )
    assert got_img2 == img
    assert got_wt2 == uncomp


def test_a_band_without_a_file_is_an_error_naming_what_was_tried(tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    with pytest.raises(FileNotFoundError) as err:
        tractor_tile.find_band_files("254.289", "g", [first, second])
    message = str(err.value)
    assert "tile 254.289 has no g-band image" in message
    for folder in (first, second):
        assert str(folder / "calexp-CFIS_254_289.fits") in message
    assert "tractor.bands" in message


def test_a_band_without_a_weight_is_an_error_unless_declared_weightless(
        tmp_path):
    image = tmp_path / "CFIS.254.289.u.fits"
    image.write_bytes(b"img")
    with pytest.raises(FileNotFoundError) as err:
        tractor_tile.find_band_files("254.289", "u", [tmp_path])
    message = str(err.value)
    assert "tile 254.289 has no u-band weight" in message
    assert str(tmp_path / "CFIS.254.289.u.weight.fits.fz") in message
    assert "tractor.weightless_bands" in message
    assert tractor_tile.find_band_files(
        "254.289", "u", [tmp_path], weightless=("u",)
    ) == (image, None, "megapipe")
    # An HSC calexp holds its own variance.
    calexp = tmp_path / "calexp-CFIS_254_289.fits"
    calexp.write_bytes(b"img")
    assert tractor_tile.find_band_files(
        "254.289", "g", [tmp_path]) == (calexp, None, "hsc")


def test_tractor_reads_the_r_image_detection_ran_on(tmp_path):
    """The tile's own r image comes before band_dirs, which need not hold it."""
    own = (tmp_path / "output/run_sp_tile_Git/get_images_runner/output"
           / "CFIS_image-254-289.fits")
    own.parent.mkdir(parents=True)
    own.write_bytes(b"img")
    bands = tmp_path / "bands"
    bands.mkdir()
    (bands / "CFIS.254.289.r.fits").write_bytes(b"other")
    (bands / "CFIS.254.289.u.fits").write_bytes(b"u")
    for name in ("r", "u"):
        (bands / f"CFIS.254.289.{name}.weight.fits").write_bytes(b"wt")
    weight = (tmp_path / "output/run_sp_tile_Uz/uncompress_fits_runner/output"
              / "CFIS_weight-254-289.fits")
    weight.parent.mkdir(parents=True)
    weight.write_bytes(b"wt")
    for dirs in ([], [bands]):
        assert tractor_tile.find_band_files(
            "254.289", "r", dirs, sp_run=tmp_path)[0] == own
    assert tractor_tile.find_band_files(
        "254.289", "u", [bands], sp_run=tmp_path)[0].name == "CFIS.254.289.u.fits"


def test_native_psf_stamps_vectorized_parity():
    rng = np.random.default_rng(7)
    n = 15
    psfs = rng.uniform(0.0, 1.0, size=(n, 51, 51))
    offsets = rng.uniform(-0.5, 0.5, size=(n, 2))
    sampling = 0.7

    got = native_psf_stamps(psfs, sampling, offsets=offsets, lanczos_a=7)
    n_native = int(51 * sampling) | 1
    ref = np.empty((n, n_native, n_native))
    for i, (psf, (dx, dy)) in enumerate(zip(psfs, offsets)):
        kx = _resample_matrix(51, n_native, sampling, dx, a=7)
        ky = _resample_matrix(51, n_native, sampling, dy, a=7)
        ref[i] = ky @ psf @ kx.T

    np.testing.assert_allclose(got, ref, rtol=1e-13, atol=1e-13)


def test_local_wcs_list_and_fourth_moments_parity():
    import galsim
    import galsim.hsm as hsm

    w = _tan_wcs()
    gw = galsim.AstropyWCS(wcs=w)
    pos = np.array([[100.2, 200.8], [950.4, 1800.1], [1900.7, 3500.3]])
    fast = local_wcs_list(w, pos)
    ref = [gw.local(image_pos=galsim.PositionD(float(x), float(y))) for x, y in pos]
    for a, b in zip(fast, ref):
        np.testing.assert_allclose(a.getMatrix(), b.getMatrix(), rtol=1e-13, atol=1e-13)

    # Fourth moments batch vs scalar
    yy, xx = np.mgrid[:31, :31] - 15.0
    stamps = np.stack(
        [
            np.exp(-0.5 * ((xx - 0.1) ** 2 / 7.0 + (yy + 0.2) ** 2 / 9.0)),
            np.exp(-0.5 * ((xx + 0.3) ** 2 / 11.0 + (yy - 0.1) ** 2 / 6.0)),
            np.exp(-0.5 * (xx**2 / 8.0 + yy**2 / 8.0 + 0.2 * xx * yy / 8.0)),
        ]
    )
    batch_rows = _compute_psf_shapes_batch(stamps, fast)
    ref_rows = np.array(
        [
            _hsm_row(
                s,
                hsm.FindAdaptiveMom(
                    galsim.Image(s, wcs=wl), strict=False, use_sky_coords=True
                ),
                wl,
            )
            for s, wl in zip(stamps, fast)
        ]
    )
    np.testing.assert_allclose(batch_rows, ref_rows, rtol=1e-12, atol=1e-12)


def test_vignetmaker_stamps_and_register_categories_bit_identical():
    rng = np.random.default_rng(123)
    img = rng.normal(0, 1, size=(120, 140)).astype(np.float32)
    pos = np.array([[5.2, 6.8], [60.4, 70.1], [118.6, 138.2], [20.0, 20.0]])
    stamps, int_pos, offsets = get_stamps(img, pos, rad=10)
    assert stamps.shape == (4, 21, 21)
    # Interior check
    np.testing.assert_array_equal(stamps[1], img[50:71, 60:81])
    # Edge zero-padding check
    assert np.all(stamps[0, :5, :] == 0.0)
    assert np.all(stamps[2, -9:, :] == 0.0)

    # Bit-identical categorical registration
    tile_wcs = _tan_wcs(crval=(180.0, 30.0), crpix=(500.0, 500.0), rot_deg=0.0)
    epoch_wcs = _tan_wcs(crval=(180.02, 29.99), crpix=(400.0, 450.0), rot_deg=1.2)
    seg = np.zeros((1000, 1000), dtype=np.int32)
    for oid in range(1, 30):
        ry = rng.integers(50, 950)
        rx = rng.integers(50, 950)
        seg[ry - 5 : ry + 6, rx - 5 : rx + 6] = oid
    centres = rng.integers(100, 800, size=(24, 2))
    obj_nums = np.arange(1, 25, dtype=np.int64)
    got = register_categories_batch(
        seg, tile_wcs, epoch_wcs, centres, (51, 51), obj_nums
    )
    for k in range(len(obj_nums)):
        ref = register_categories(
            seg, tile_wcs, epoch_wcs, centres[k], (51, 51), int(obj_nums[k])
        )
        np.testing.assert_array_equal(got[k]["SEG_VIGNET"], ref["SEG_VIGNET"])
        np.testing.assert_array_equal(got[k]["NEIGHBOUR"], ref["NEIGHBOUR"])
        np.testing.assert_array_equal(got[k]["OFF_TILE"], ref["OFF_TILE"])


def test_ngmix_jacobian_and_uberseg_parity():
    w = _tan_wcs()
    ra, dec = 180.01, 30.02
    xy = np.ravel(w.all_world2pix(ra, dec, 1))
    j_world = get_galsim_jacobian(w, ra, dec)
    j_img = get_galsim_jacobian(w, ra, dec, image_pos=xy)
    np.testing.assert_allclose(
        j_img.getMatrix(), j_world.getMatrix(), rtol=1e-13, atol=1e-13
    )

    # UberSeg EDT + tie-guard must be bit-for-bit identical to full cKDTree,
    # including exact equidistant Voronoi-boundary ties.
    seg = np.zeros((51, 51), dtype=np.int32)
    seg[23:28, 23:28] = 10
    seg[23:28, 33:38] = 20  # equidistant tie along column 30
    seg[10:15, 34:39] = 25
    seg[38:42, 11:15] = 30
    got = uberseg_mask(seg, 10, dilate_neighbour=0)

    obj_pix = np.argwhere(seg != 0)
    labels = seg[seg != 0]
    grid = np.indices(seg.shape).reshape(2, -1).T
    _, nearest = cKDTree(obj_pix).query(grid)
    ref = labels[nearest].reshape(seg.shape) != 10
    np.testing.assert_array_equal(got, ref)


def test_tractor_jax_unified_sky_cache():
    from shapepipe.modules.tractor_package import jax_backend
    rng = np.random.default_rng(99)
    n_scenes, n_bands, s = 4, 2, 32
    yy, xx = np.mgrid[:21, :21] - 10.0
    psf = np.exp(-0.5 * (xx**2 + yy**2) / 1.8**2).astype(np.float32)
    psf /= psf.sum()
    psf_stack = np.broadcast_to(psf[None, None], (1, n_bands, 21, 21)).copy()
    psf_k = jax_backend.precompute_psf_k(psf_stack, jax_backend.fft_size(s))

    data = rng.normal(0.0, 0.1, size=(n_scenes, n_bands, s, s)).astype(np.float32)
    data[:, :, 14:19, 14:19] += 5.0
    ivar = np.full((n_scenes, n_bands, s, s), 100.0, dtype=np.float32)
    psf_idx = np.zeros(n_scenes, dtype=np.int32)
    x0 = np.full((n_scenes, 1), 16.0, dtype=np.float32)
    y0 = np.full((n_scenes, 1), 16.0, dtype=np.float32)
    theta0 = np.tile(np.array([0.0, 0.0, 0.3, 1.0, 0.0, 0.0], np.float32), (n_scenes, 1, 1))
    point = np.zeros((n_scenes, 1), dtype=bool)
    active = np.ones((n_scenes, 1), dtype=bool)
    sig_w = np.full(n_scenes, 3.0, dtype=np.float32)

    jax_backend._COMPILED_FIT.clear()
    r_nosky = jax_backend.fit_scenes(
        data, ivar, psf_k, psf_idx, x0, y0, theta0, point, active,
        n_iter=8, chunk=8, sky=False, sig_w=sig_w,
    )
    n_compiled_after_nosky = len(jax_backend._COMPILED_FIT)
    sky_pedestal = 0.25
    r_sky = jax_backend.fit_scenes(
        data + sky_pedestal, ivar, psf_k, psf_idx, x0, y0, theta0, point, active,
        n_iter=8, chunk=8, sky=True, sig_w=sig_w,
    )
    # sky=True must reuse the exact same compiled XLA executable and recover
    # the pedestal-free flux when a constant sky offset is added.
    assert len(jax_backend._COMPILED_FIT) == n_compiled_after_nosky
    assert np.all(np.isfinite(r_nosky["flux"]))
    assert np.all(np.isfinite(r_sky["flux"]))
    np.testing.assert_allclose(r_sky["flux"], r_nosky["flux"], rtol=0.15, atol=5.0)


def test_psfex_interp_fork_worker_matches_serial(tmp_path):
    import multiprocessing
    import sys
    from concurrent.futures import ProcessPoolExecutor
    from astropy.io import fits
    from shapepipe.modules.psfex_interp_package import psfex_interp as pi

    if sys.platform != "linux":
        pytest.skip("fork pool path is Linux-only")

    # Build two minimal valid PSFEx .psf files
    yy, xx = np.mgrid[:21, :21] - 10.0
    psf_paths = []
    for idx, sigma in enumerate((2.0, 2.4)):
        stamp = np.exp(-0.5 * (xx**2 + yy**2) / sigma**2).astype(np.float32)
        stamp /= stamp.sum()
        mask = stamp[None, :, :]  # 1 basis component (deg 0)
        col = fits.Column(
            name="PSF_MASK",
            format=f"{mask.size}E",
            dim="(21,21,1)",
            array=mask.reshape(1, -1),
        )
        hdu = fits.BinTableHDU.from_columns([col], name="PSF_DATA")
        hdu.header["POLNAXIS"] = 2
        hdu.header["POLNGRP"] = 1
        hdu.header["POLGRP1"] = 1
        hdu.header["POLGRP2"] = 1
        hdu.header["POLNAME1"] = "X_IMAGE"
        hdu.header["POLNAME2"] = "Y_IMAGE"
        hdu.header["POLZERO1"] = 500.0
        hdu.header["POLZERO2"] = 500.0
        hdu.header["POLSCAL1"] = 500.0
        hdu.header["POLSCAL2"] = 500.0
        hdu.header["POLDEG1"] = 0
        hdu.header["PSF_SAMP"] = 1.0
        hdu.header["PSFAXIS1"] = 21
        hdu.header["PSFAXIS2"] = 21
        hdu.header["PSFAXIS3"] = 1
        hdu.header["ACCEPTED"] = 50
        hdu.header["CHI2"] = 1.0
        p = tmp_path / f"test_ccd{idx}.psf"
        fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(p)
        psf_paths.append(str(p))

    w0 = _tan_wcs(crval=(180.0, 30.0), crpix=(500.0, 500.0), rot_deg=0.0)
    w1 = _tan_wcs(crval=(180.01, 30.01), crpix=(500.0, 500.0), rot_deg=0.5)
    all_id = np.array([101, 102, 103, 104], dtype=np.int64)
    ra0, dec0 = w0.all_pix2world([450.2, 520.7], [480.3, 510.9], 0)
    ra1, dec1 = w1.all_pix2world([470.5, 530.1], [490.4, 515.6], 0)
    gal_pos = np.column_stack([np.concatenate([ra0, ra1]), np.concatenate([dec0, dec1])])
    tasks = [
        ("exp1", 0, psf_paths[0], np.array([0, 1]), w0),
        ("exp1", 1, psf_paths[1], np.array([2, 3]), w1),
    ]
    ctx_data = (all_id, gal_pos, None, True, 20, 2.0, 0.0, True, False)

    serial = [pi._eval_ccd_task(t, ctx_data) for t in tasks]
    pi._ME_INTERP_CTX = ctx_data
    try:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=2, mp_context=ctx) as pool:
            forked = list(pool.map(pi._run_ccd_fork_worker, tasks))
    finally:
        pi._ME_INTERP_CTX = None

    assert len(forked) == len(serial) == 2
    for s_res, f_res in zip(serial, forked):
        np.testing.assert_array_equal(f_res[3], s_res[3])
        np.testing.assert_allclose(f_res[4], s_res[4], rtol=1e-11, atol=1e-13)
        np.testing.assert_allclose(f_res[5], s_res[5], rtol=1e-11, atol=1e-13)
        np.testing.assert_allclose(f_res[6], s_res[6], rtol=1e-11, atol=1e-13)


def test_completeness_dynamic_counts_and_allocation_packing(tmp_path, monkeypatch):
    import sys
    from pathlib import Path

    wf_scripts = Path(__file__).resolve().parents[2] / "workflow" / "scripts"
    if str(wf_scripts) not in sys.path:
        sys.path.insert(0, str(wf_scripts))
    import allocation
    import completeness

    # exp_psf dynamic sextractor count when BACKGROUND_RMS is omitted
    exp_dir = tmp_path / "exp_run"
    sx_out = exp_dir / "sextractor_runner" / "output"
    sx_out.mkdir(parents=True)
    for i in range(80):
        (sx_out / f"f{i}.fits").write_bytes(b"x")
    mq_out = exp_dir / "mask_query_runner" / "output"
    mq_out.mkdir(parents=True)
    for i in range(40):
        (mq_out / f"m{i}.fits").write_bytes(b"x")
    pr_out = exp_dir / "psfex_reg_runner" / "output"
    pr_out.mkdir(parents=True)
    (pr_out / "reg.json").write_bytes(b"{}")

    monkeypatch.delenv("SP_EXP_SX_CHECKIMAGE", raising=False)
    ok_default, _ = completeness.check_counts("exp_psf", exp_dir)
    assert not ok_default

    monkeypatch.setenv("SP_EXP_SX_CHECKIMAGE", "BACKGROUND")
    ok_bg_only, details = completeness.check_counts("exp_psf", exp_dir)
    assert ok_bg_only
    sx_row = [d for d in details if d[0] == "sextractor_runner"][0]
    assert sx_row[1] == 80 and sx_row[2] == 80

    # tile_vignets dynamic vignetmaker count when background_rms is skipped
    vig_dir = tmp_path / "vig_run"
    (vig_dir / "psfex_interp_runner" / "output").mkdir(parents=True)
    (vig_dir / "psfex_interp_runner" / "output" / "psf.sqlite").write_bytes(b"x")
    vm_out = vig_dir / "vignetmaker_runner" / "output"
    vm_out.mkdir(parents=True)
    for name in ("image", "weight", "flag", "background"):
        (vm_out / f"{name}.sqlite").write_bytes(b"x")

    monkeypatch.delenv("SP_VIGNET_SKIP_BKG_RMS", raising=False)
    ok_v_default, _ = completeness.check_counts("tile_vignets", vig_dir)
    assert not ok_v_default

    monkeypatch.setenv("SP_VIGNET_SKIP_BKG_RMS", "1")
    ok_v_skip, v_details = completeness.check_counts("tile_vignets", vig_dir)
    assert ok_v_skip
    vm_row = [d for d in v_details if d[0] == "vignetmaker_runner"][0]
    assert vm_row[1] == 4 and vm_row[2] == 4

    # allocation.packing_args respects psf_backend=cpu even when GPU server runs Tractor
    args_gpu = allocation.packing_args(
        {"psf_model": "psfex", "psfex_reg_prior": "stack5", "psf_backend": "auto", "ngmix_backend": "jax"},
        cores=8,
        has_jax_gpu=True,
        tr_wants_gpu=True,
    )
    assert "exp_psf=4" in args_gpu
    assert "tile_tractor=2" in args_gpu

    args_psf_cpu = allocation.packing_args(
        {"psf_model": "psfex", "psfex_reg_prior": "stack5", "psf_backend": "cpu", "ngmix_backend": "jax"},
        cores=8,
        has_jax_gpu=True,
        tr_wants_gpu=True,
    )
    assert "exp_psf=2" in args_psf_cpu
    assert "tile_tractor=2" in args_psf_cpu

    args_cpu = allocation.packing_args(
        {"psf_model": "psfex", "psfex_reg_prior": "stack5", "psf_backend": "cpu", "ngmix_backend": "numba"},
        cores=16,
        has_jax_gpu=False,
        tr_wants_gpu=False,
    )
    assert "exp_psf=2" in args_cpu
    assert "exp_psf:mem_mb=12000*attempt" in args_cpu
    assert not any(a.startswith("tile_tractor=") for a in args_cpu)

    args_psfex = allocation.packing_args(
        {"psf_model": "psfex", "psfex_reg_prior": "fp_global", "psf_backend": "auto", "ngmix_backend": "numba"},
        cores=16,
        has_jax_gpu=False,
        tr_wants_gpu=False,
    )
    assert "exp_psf:mem_mb=8000*attempt" in args_psfex

    args_fake = allocation.packing_args(
        {"psf_model": "fake", "psfex_reg_prior": "stack5", "psf_backend": "auto", "ngmix_backend": "numba"},
        cores=16,
        has_jax_gpu=False,
        tr_wants_gpu=False,
    )
    assert "exp_psf:mem_mb=8000*attempt" in args_fake

    assert allocation.aperture_threads({}, cores=24) is None
    assert allocation.aperture_threads({"aperture_photometry": {"n_workers": 2}}, cores=4) is None
    assert allocation.aperture_threads({"aperture_photometry": {"n_workers": 1}}, cores=24) == 4
    assert allocation.aperture_threads({"aperture_photometry": {"n_workers": 2}}, cores=24) == 4
    assert allocation.aperture_threads({"aperture_photometry": {"n_workers": 8}}, cores=24) == 8


def test_allocation_check_jax_fails_loudly_when_missing(monkeypatch):
    """check_jax verifies `import jax` in the unpacked sandbox and exits naming
    JAX and the image tag to pull when it fails."""
    import subprocess
    from types import SimpleNamespace
    from workflow.scripts import allocation

    assert allocation.uses_pixel_psf({"psf_model": "psfex", "psfex_reg_prior": "stack5"})
    assert not allocation.uses_pixel_psf({"psf_model": "psfex", "psfex_reg_prior": "fp_global"})
    assert not allocation.uses_pixel_psf({"psf_model": "fake", "psfex_reg_prior": "stack5"})

    seen = []

    def fake_run(cmd, **_kw):
        seen.append(cmd)
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)
    cfg = {
        "machine": "candide",
        "container": "/img/shapepipe.sif",
        "pythonpath": "/opt/jaxcpu",
        "psf_model": "psfex",
        "psfex_reg_prior": "stack5",
    }
    allocation.check_jax(cfg, "/tmp/sandbox", {})
    assert seen and "PYTHONPATH=/opt/jaxcpu" in seen[0]
    assert "JAX_PLATFORMS=cpu" in seen[0]
    assert seen[0][-3:] == ["python", "-c", "import jax"]

    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *_a, **_kw: SimpleNamespace(
            returncode=1, stdout="", stderr="ModuleNotFoundError: No module named 'jax'\n"
        ),
    )
    with pytest.raises(SystemExit, match="JAX.*docker://ghcr\\.io/cosmostat/shapepipe:edge"):
        allocation.check_jax(cfg, "/tmp/sandbox", {})


@pytest.mark.parametrize("band, name", [
    ("g", "calexp-CFIS_97_331.fits"),
    ("z", "WISHES.97.331.z.fits"),
])
def test_hsc_images_of_tiles_below_100_are_found(tmp_path, band, name):
    """The archive writes these tiles' numbers without leading zeros."""
    (tmp_path / name).touch()
    assert tractor_tile.find_band_files("097.331", band, [tmp_path]) == (
        tmp_path / name, None, "hsc"
    )
