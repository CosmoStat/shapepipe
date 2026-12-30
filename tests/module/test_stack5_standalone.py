"""End-to-end tests for standalone zero-PSFEx stack-5 (rung2_nonaffine + chromatic + GPU server)."""

import json
import logging
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

import galsim
import jax.numpy as jnp
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from shapepipe.modules.jax_psf_package.colour_term import (
    MEAN_STAR_BLN_644,
    MEAN_STAR_VDCR,
)
from shapepipe.modules.jax_psf_package.gpu_server import submit_to_server
from shapepipe.modules.jax_psf_package.pipeline import write_jax_star_field
from shapepipe.modules.jax_psf_package.render import model_basis_derivatives
from shapepipe.modules.psfex_interp_package import psfex_interp
from shapepipe.modules.psfex_interp_package.psfex_interp import PSFExInterpolator
from shapepipe.modules.psfex_reg_package import star_field as sf
from shapepipe.modules.psfex_reg_runner import fit_psf, psfex_reg_runner
from shapepipe.pipeline.config import CustomParser, SetUpParser
from workflow.scripts import run_config


def _write_synthetic_star_ldac(path: Path, ccd: int, rng: np.random.Generator, n_stars: int = 36):
    n_nat = 51
    yy, xx = np.mgrid[:n_nat, :n_nat]
    c = n_nat // 2
    x_img = rng.integers(200, 1850, size=n_stars).astype(np.float64)
    y_img = rng.integers(300, 4300, size=n_stars).astype(np.float64)
    dx = rng.uniform(-0.4, 0.4, size=n_stars)
    dy = rng.uniform(-0.4, 0.4, size=n_stars)
    xwin = x_img + dx
    ywin = y_img + dy

    # Elliptical Gaussian PSF with mild focal-plane gradient + clean SNR=120 noise
    sig = 2.0
    g1 = 0.025 + 0.005 * ((ccd % 4) - 1.5)
    g2 = -0.015
    vignets = np.empty((n_stars, n_nat, n_nat), dtype=np.float32)
    flux = rng.uniform(3.0e4, 1.5e5, size=n_stars)
    for i in range(n_stars):
        rx = (xx - c) - dx[i]
        ry = (yy - c) - dy[i]
        ux = (1.0 - g1) * rx - g2 * ry
        uy = -g2 * rx + (1.0 + g1) * ry
        stamp = np.exp(-0.5 * (ux * ux + uy * uy) / (sig**2))
        stamp /= np.sum(stamp)
        vignets[i] = (flux[i] * stamp + rng.normal(0.0, 12.0, size=(n_nat, n_nat))).astype(np.float32)

    hdr_cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    2",
        "NAXIS1  =                 2112",
        "NAXIS2  =                 4644",
        "GAIN    =                1.585",
        "DATASEC = '[33:2080,1:4612]'",
        "RA      = '09:36:00.00'",
        "DEC     = '+60:00:00.0'",
        "HA      = '+01:00:00.0'",
        "AIRMASS =                 1.25",
        "CTYPE1  = 'RA---TAN'",
        "CTYPE2  = 'DEC--TAN'",
        "CRVAL1  =                144.0",
        "CRVAL2  =                 60.0",
        "CRPIX1  =               1024.5",
        "CRPIX2  =               2306.5",
        "CD1_1   =          -5.19444E-5" if ccd < 18 else "CD1_1   =           5.19444E-5",
        "CD1_2   =                  0.0",
        "CD2_1   =                  0.0",
        "CD2_2   =          -5.19444E-5" if ccd < 18 else "CD2_2   =           5.19444E-5",
        "END",
    ]
    imhead_arr = np.array([f"{s:<80}" for s in hdr_cards], dtype="S80")
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name="Field Header Card", format=f"{80 * len(hdr_cards)}A", dim=f"(80,{len(hdr_cards)})", array=[imhead_arr])],
        name="LDAC_IMHEAD",
    )
    objs = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="NUMBER", format="1J", array=np.arange(1, n_stars + 1, dtype=np.int32)),
            fits.Column(name="VIGNET", format=f"{n_nat * n_nat}E", dim=f"({n_nat},{n_nat})", array=vignets),
            fits.Column(name="XWIN_IMAGE", format="1D", array=xwin),
            fits.Column(name="YWIN_IMAGE", format="1D", array=ywin),
            fits.Column(name="X_IMAGE", format="1E", array=x_img.astype(np.float32)),
            fits.Column(name="Y_IMAGE", format="1E", array=y_img.astype(np.float32)),
            fits.Column(name="XWIN_WORLD", format="1D", array=144.0 + (xwin - 1024.0) * 5.2e-5),
            fits.Column(name="YWIN_WORLD", format="1D", array=60.0 + (ywin - 2306.0) * 5.2e-5),
            fits.Column(name="SNR_WIN", format="1E", array=np.full(n_stars, 120.0, dtype=np.float32)),
            fits.Column(name="MAG_AUTO", format="1E", array=np.full(n_stars, 20.0, dtype=np.float32)),
            fits.Column(name="FLUX_AUTO", format="1E", array=flux.astype(np.float32)),
        ],
        name="LDAC_OBJECTS",
    )
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(path, overwrite=True)


def test_config_exp_jax_psf_parses_cleanly(monkeypatch):
    cfg_path = Path(__file__).resolve().parents[2] / "workflow" / "config" / "cfis" / "config_exp_jax_psf.ini"
    monkeypatch.setenv("SP_RUN", "/tmp/sp_run")
    monkeypatch.setenv("SP_CONFIG", str(cfg_path.parent))
    monkeypatch.setenv("SP_STAR_MASK", "none")
    monkeypatch.setenv("SP_GAIA_COLOUR_CAT", "/gaia.h5")
    parser = SetUpParser(str(cfg_path))
    cfg = parser.config
    cfg.read(str(cfg_path))
    mods = cfg.getlist("EXECUTION", "MODULE")
    assert "psfex_runner" not in mods
    assert "psfex_reg_runner" in mods
    assert "psfex_interp_runner" in mods
    assert cfg.getlist("PSFEX_REG_RUNNER", "FILE_EXT") == [".fits", ".fits"]
    assert cfg.getlist("PSFEX_INTERP_RUNNER", "FILE_EXT") == [".psf", ".fits"]
    assert cfg.getexpanded("PSFEX_REG_RUNNER", "GAIA_COLOUR_CAT") == "/gaia.h5"


def _write_model(path, star_field, g1=0.03, **cards):
    """A sheared Gaussian model whose ``STAR_FIELD`` slots are constant
    ``(dg1, dg2, dlnT)`` triplets; ``None`` writes no star field."""
    n = 51
    model = galsim.Gaussian(sigma=2.0).shear(g1=g1, g2=-0.02).drawImage(
        nx=n, ny=n, scale=1.0, method="no_pixel", dtype=float
    ).array
    basis = np.zeros((6, n, n))
    basis[0] = model
    table = fits.BinTableHDU.from_columns(
        [fits.Column(name="PSF_MASK", format=f"{basis.size}E",
                     dim=f"({n},{n},6)", array=basis[None])]
    )
    table.header.update(
        POLDEG1=2, POLZERO1=1024.0, POLSCAL1=1024.0, POLZERO2=2306.0,
        POLSCAL2=2306.0, PSF_SAMP=1.0, ACCEPTED=80, CHI2=1.0, **cards,
    )
    hdul = fits.HDUList([fits.PrimaryHDU(), table])
    if star_field is not None:
        grid = np.broadcast_to(
            np.array(star_field)[:, :, None, None],
            (len(star_field), 3, sf.GRID_NY, sf.GRID_NX),
        )
        write_jax_star_field(hdul, {
            "grid": grid, "stamps": np.asarray(model_basis_derivatives(jnp.asarray(model)))})
    hdul.writeto(path)


def _validation_table(tmp_path, name, star_cat, star_field, held_out=False, **cards):
    """Validation table of :func:`_write_model`'s model."""
    out = tmp_path / name
    out.mkdir()
    psf = out / "model-1234567-5.psf"
    _write_model(psf, star_field, **cards)
    PSFExInterpolator(
        str(psf), str(star_cat), str(out), "-1234567-5",
        logging.getLogger("test_validation"),
        pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
        galaxies_held_out=held_out,
    ).process_validation()
    return fits.getdata(out / "validation_psf-1234567-5.fits", 2)


def test_validation_records_the_galaxies_psf_at_held_out_stars(tmp_path):
    """``HSM_*_PSF_GAL_ZEROFLUX``, ``HSM_*_PSF`` and ``HSM_*_PSF_GAL`` are the
    moments of ``STAR_FIELD``'s slots 0 (every star, zero flux), 1 (without the
    held-out stars) and 2 (every star, slot 1's magnitude), and all agree for a
    model without a star field."""
    star_cat = tmp_path / "star_split_ratio_10-1234567-5.fits"
    _write_synthetic_star_ldac(star_cat, 5, np.random.default_rng(1), n_stars=6)
    every_star, train_only = (0.01, 0.0, 0.03), (-0.01, 0.005, 0.0)
    zero_flux = (0.01, -0.01, -0.02)

    both = _validation_table(
        tmp_path, "both", star_cat, (zero_flux, train_only, every_star)
    )
    galaxy = _validation_table(tmp_path, "galaxy", star_cat, (every_star,) * 3)
    held_out = _validation_table(tmp_path, "held_out", star_cat, (train_only,) * 3)
    faint = _validation_table(tmp_path, "faint", star_cat, (zero_flux,) * 3)
    plain = _validation_table(tmp_path, "plain", star_cat, None)

    for moment in ("G1", "G2", "T", "M4_1", "M4_2", "RHO4", "FLAG"):
        psf, psf_gal = f"HSM_{moment}_PSF", f"HSM_{moment}_PSF_GAL"
        np.testing.assert_array_equal(both[psf_gal], galaxy[psf])
        np.testing.assert_array_equal(both[psf], held_out[psf])
        np.testing.assert_array_equal(both[f"{psf_gal}_ZEROFLUX"], faint[psf])
        np.testing.assert_array_equal(plain[psf_gal], plain[psf])
        np.testing.assert_array_equal(plain[f"{psf_gal}_ZEROFLUX"], plain[psf])
    assert (both["HSM_FLAG_PSF_GAL"] == 0).all()
    dg = np.hypot(
        both["HSM_G1_PSF_GAL"] - both["HSM_G1_PSF"],
        both["HSM_G2_PSF_GAL"] - both["HSM_G2_PSF"],
    )
    np.testing.assert_allclose(dg, np.hypot(0.02, 0.005), rtol=0.05)
    np.testing.assert_allclose(
        both["HSM_T_PSF_GAL"] / both["HSM_T_PSF"], np.exp(0.03), atol=2e-3
    )


HSM_MOMENTS = ("G1", "G2", "T", "M4_1", "M4_2", "RHO4", "FLAG")
# STAR_FIELD slots: every star at zero flux, without the held-out stars, every
# star at the latter's magnitude, without the held-out stars at zero flux.
FOUR_SLOTS = (
    (0.01, -0.01, -0.02), (-0.01, 0.005, 0.0), (0.01, 0.0, 0.03), (-0.01, -0.005, -0.05)
)


@pytest.mark.parametrize("psf, held_out", [
    ("fitted", False), ("fitted", True), ("true", False), ("true", True),
    ("given", False), ("given", True),
])
def test_star_catalogue_records_the_psf_the_tiles_measure_with(
        tmp_path, monkeypatch, psf, held_out):
    """``HSM_*_PSF_GAL_ZEROFLUX`` are the moments of the stamps the multi-epoch
    pass gives a galaxy at the star, whichever model galaxies receive."""
    star_cat = tmp_path / "star_split_ratio_10-1234567-5.fits"
    _write_synthetic_star_ldac(star_cat, 5, np.random.default_rng(1), n_stars=6)
    if psf == "true":
        truth = tmp_path / "truth"
        truth.mkdir()
        _write_model(truth / "input-1234567-5.psf", None, g1=0.05)
        monkeypatch.setenv("SP_TRUE_PSF_DIR", str(truth))
    if psf == "given":
        monkeypatch.setenv("SP_GIVEN_PSF_DIR", str(tmp_path))
    table = _validation_table(tmp_path, "model", star_cat, FOUR_SLOTS, held_out)

    wcs = WCS(fits.Header.fromstring(
        "\n".join(fits.getdata(star_cat, 1)[0][0]), sep="\n"))
    sky = np.column_stack(wcs.all_pix2world(table["X"], table["Y"], 1))
    ids = np.arange(len(table))
    stamps, shapes = psfex_interp._eval_ccd_task(
        ("1234567", 5, str(tmp_path / "model" / "model-1234567-5.psf"), ids, wcs),
        (ids, sky, None, True, 20, 2, True, held_out),
    )[4:6]
    assert len(stamps) == 6
    galaxy = psfex_interp._hsm_columns(shapes, "PSF")
    for moment in HSM_MOMENTS:
        np.testing.assert_allclose(
            table[f"HSM_{moment}_PSF_GAL_ZEROFLUX"], galaxy[f"HSM_{moment}_PSF"],
            atol=1e-5)
    dg = table["HSM_G1_PSF_GAL_ZEROFLUX"] - table["HSM_G1_PSF"]
    want = 0.03 if psf == "true" else 0.0 if held_out else 0.02
    np.testing.assert_allclose(dg, want, atol=1e-3)
    # At the reference magnitude, held-out stars alone separate the two models.
    if held_out and psf != "true":
        for moment in HSM_MOMENTS:
            np.testing.assert_array_equal(
                table[f"HSM_{moment}_PSF_GAL"], table[f"HSM_{moment}_PSF"])


def test_a_given_model_without_every_slot(tmp_path):
    """A model with the slots of every star at zero flux and without the held-out
    stars at the reference magnitude alone serves every column if it has no flux
    dependence. With one, the galaxies' model at the reference magnitude is
    flagged, and galaxies cannot take the fit without the held-out stars."""
    star_cat = tmp_path / "star_split_ratio_10-1234567-5.fits"
    _write_synthetic_star_ldac(star_cat, 5, np.random.default_rng(1), n_stars=6)
    a, b = FOUR_SLOTS[:2]
    for held_out in (False, True):
        two = _validation_table(tmp_path, f"two{held_out}", star_cat, (a, b), held_out)
        four = _validation_table(
            tmp_path, f"four{held_out}", star_cat, (a, b, a, b), held_out)
        for moment in HSM_MOMENTS:
            for model in ("PSF", "PSF_GAL", "PSF_GAL_ZEROFLUX"):
                name = f"HSM_{moment}_{model}"
                np.testing.assert_array_equal(two[name], four[name])

    flux = _validation_table(tmp_path, "flux", star_cat, (a, b), JPSF_BFT=0.01)
    assert (flux["HSM_FLAG_PSF_GAL"] == 1).all()
    assert np.isnan(flux["HSM_G1_PSF_GAL"]).all()
    assert (flux["HSM_FLAG_PSF_GAL_ZEROFLUX"] == 0).all()
    with pytest.raises(psfex_interp.MissingStarFieldSlot, match="slot 3"):
        _validation_table(tmp_path, "refused", star_cat, (a, b), True, JPSF_BFT=0.01)


@pytest.mark.parametrize("backend", ["auto", "gpu"])
def test_the_psf_server_gets_the_backend_the_run_asked_for(
        tmp_path, monkeypatch, backend):
    from shapepipe.modules.jax_psf_package import gpu_server

    sent = []
    monkeypatch.setenv("SP_JAX_SERVER", "/server.sock")
    monkeypatch.setattr(gpu_server, "submit_to_server",
                        lambda _sock, req: sent.append(req) or {"status": "ok"})
    fit_psf(["star_split_ratio_90-2236653-5.fits"], [], str(tmp_path), "stack5", "", backend)
    assert [req["backend"] for req in sent] == [backend]


def test_a_request_waits_for_the_ones_before_it(monkeypatch):
    """The server answers one request at a time, so a client's wait has no limit."""
    from shapepipe.modules.jax_psf_package import gpu_server

    answers = [b'{"ok": true, "summary": {"n": 1}}', b""]

    class Server(socket.socket):
        connect = sendall = shutdown = lambda self, *args: None

        def recv(self, _size):
            assert self.gettimeout() is None
            return answers.pop(0)

    monkeypatch.setattr(gpu_server.socket, "socket", Server)
    assert submit_to_server("/server.sock", {}) == {"n": 1}


def test_a_colour_term_without_colours_is_the_model_without_one(tmp_path):
    """What lets one default serve real photometry, a single band and simulated
    images: without star colours, stack5 fits the model the workflow runs in its
    place, to rounding."""
    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )

    rng = np.random.default_rng(11)
    paths = {"train": [], "reserve": []}
    for ccd in (5, 22):
        for group, ratio, n_stars in (("train", 90, 32), ("reserve", 10, 8)):
            path = tmp_path / f"star_split_ratio_{ratio}-2236653-{ccd}.fits"
            _write_synthetic_star_ldac(path, ccd, rng, n_stars=n_stars)
            paths[group].append(str(path))
    pos = np.column_stack([a.ravel() for a in np.meshgrid(
        np.linspace(60, 2000, 5), np.linspace(60, 4500, 7))])

    def stamps(prior):
        out = tmp_path / prior
        run_standalone_rung2_exposure(
            train_paths=paths["train"], reserve_paths=paths["reserve"],
            out_psf_dir=str(out), prior_mode=prior, backend="cpu")
        return np.array([
            psfex_interp.evaluate_psfex(
                str(out / f"{Path(p).stem}.psf"), pos, star_thresh=12, chi2_thresh=5,
                star_field_slot=slot)
            for p in paths["train"] for slot in range(4)])

    plain = stamps(run_config.PIXEL_PSF_PRIORS["stack5"])
    np.testing.assert_allclose(stamps("stack5"), plain, rtol=0, atol=1e-8 * plain.max())


def test_standalone_rung2_and_validation_and_server_roundtrip(tmp_path):
    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )

    rng = np.random.default_rng(7)
    train_paths, reserve_paths = [], []
    for ccd in (5, 22):
        tr = tmp_path / f"star_split_ratio_90-2236653-{ccd}.fits"
        te = tmp_path / f"star_split_ratio_10-2236653-{ccd}.fits"
        _write_synthetic_star_ldac(tr, ccd, rng, n_stars=32)
        _write_synthetic_star_ldac(te, ccd, rng, n_stars=8)
        train_paths.append(str(tr))
        reserve_paths.append(str(te))

    out_psf = tmp_path / "psf_out"
    summary = run_standalone_rung2_exposure(
        train_paths=train_paths,
        reserve_paths=reserve_paths,
        out_psf_dir=str(out_psf),
        prior_mode="stack5",
    )
    assert summary["status"] == "ok"
    assert summary["n_regularized"] == 2
    assert summary["chromatic_mode"] == "phys_prior"

    # Verify written .psf files pass psfex_interp VALIDATION (with psfex_cat_path=None)
    # and MULTI-EPOCH chromatic evaluation!
    for ccd, te_path in zip((5, 22), reserve_paths):
        psf_file = out_psf / f"star_split_ratio_90-2236653-{ccd}.psf"
        assert psf_file.is_file()
        with fits.open(psf_file) as hdul:
            hdr = hdul[1].header
            assert hdr["PSFREG_P"] == "stack5"
            assert hdr["JPSF_LA"] == 7
            assert hdr["JPSF_CM"] == "phys_prior"
            assert "JPSF_RBL" in hdr
            assert "JPSF_RVD" in hdr
            assert "STAR_FIELD" in hdul
            assert "STAR_FIELD_STAMPS" in hdul

        val_out = tmp_path / f"val_{ccd}"
        val_out.mkdir()
        interp = PSFExInterpolator(
            str(psf_file),
            te_path,
            str(val_out),
            f"-2236653-{ccd}",
            logging.getLogger("test_stack5"),
            pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
            star_thresh=12,
            chi2_thresh=5,
            reserve_gate={"max_dg": 0.04, "max_dT": 0.08, "ref_n": 12},
        )
        interp.process_validation(psfex_cat_path=None)
        val = fits.getdata(val_out / f"validation_psf-2236653-{ccd}.fits", 2)
        assert (val["HSM_FLAG_PSF_GAL"] == 0).all()
        assert not np.array_equal(val["HSM_G1_PSF_GAL"], val["HSM_G1_PSF"])

        # Chromatic shift works on the written standalone .psf
        pos = np.array([[1000.0, 2000.0], [1000.0, 2000.0]])
        s0 = interp.interpsfex(str(psf_file), pos)
        s1 = interp.interpsfex(
            str(psf_file),
            pos,
            chrom_sed=(
                np.array([MEAN_STAR_BLN_644 + 0.02, MEAN_STAR_BLN_644]),
                np.array([MEAN_STAR_VDCR, MEAN_STAR_VDCR]),
                np.array([True, False]),
            ),
        )
        np.testing.assert_array_equal(s1[1], s0[1])
        assert not np.allclose(s1[0], s0[0])

    # Verify Unix-socket gpu_server roundtrip
    sock = str(tmp_path / "jaxpsf.sock")
    stats_file = tmp_path / "stats.json"
    srv_out = tmp_path / "psf_srv"
    env = dict(os.environ, JAX_PLATFORMS="cpu", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    proc = subprocess.Popen(
        [sys.executable, "-m", "shapepipe.modules.jax_psf_package.gpu_server", sock, str(stats_file)],
        env=env,
    )
    try:
        t0 = time.time()
        while not os.path.exists(sock) and time.time() - t0 < 60.0:
            assert proc.poll() is None, f"server exited early with {proc.returncode}"
            time.sleep(0.2)
        assert os.path.exists(sock)
        srv_summary = submit_to_server(
            sock,
            {
                "train_paths": train_paths,
                "reserve_paths": reserve_paths,
                "out_psf_dir": str(srv_out),
                "prior_mode": "stack5",
                "gaia_cat": "",
                "backend": "auto",
            },
        )
        assert srv_summary["status"] == "ok"
        # A server without a GPU refuses a stage that asks for one.
        with pytest.raises(RuntimeError, match="no GPU device"):
            submit_to_server(sock, {"train_paths": train_paths, "reserve_paths": [],
                                    "prior_mode": "stack5", "gaia_cat": "",
                                    "out_psf_dir": str(srv_out), "backend": "gpu"})
        assert (srv_out / "star_split_ratio_90-2236653-5.psf").is_file()
    finally:
        proc.terminate()
        proc.wait(timeout=30)
    stats = json.loads(stats_file.read_text())
    assert stats["exposures"] == 1
    assert stats["errors"] == 1


def test_too_few_stars_writes_rejected_psf_and_drops_exposure(tmp_path, monkeypatch):
    """An exposure with fewer than 20 usable training stars writes ACCEPTED=0
    .psf files so psfex_interp, completeness, persist_exp, allocation and
    build_forest drop it cleanly instead of failing exp_psf."""
    import sqlite3

    from shapepipe.modules.jax_psf_package.pipeline import (
        run_standalone_rung2_exposure,
    )
    from workflow.scripts import allocation, build_forest, completeness, persist_exp

    exp_id = "2236653"
    exp_dir = tmp_path / "exp" / exp_id[:2] / exp_id
    stage_dir = exp_dir / "output" / "run_sp_exp_SxSePsf"
    for sub in (
        "detection_runner/output",
        "setools_runner/output/rand_split",
        "psfex_runner/output",
        "psfex_reg_runner/output",
        "psfex_interp_runner/output",
        "psfex_interp_runner/logs",
    ):
        (stage_dir / sub).mkdir(parents=True, exist_ok=True)
    for i in range(120):
        (stage_dir / "detection_runner/output" / f"f{i}").write_bytes(b"")

    rng = np.random.default_rng(19)
    train_paths, reserve_paths = [], []
    for ccd in (5, 22):
        tr = stage_dir / "setools_runner/output/rand_split" / f"star_split_ratio_90-{exp_id}-{ccd}.fits"
        te = stage_dir / "setools_runner/output/rand_split" / f"star_split_ratio_10-{exp_id}-{ccd}.fits"
        _write_synthetic_star_ldac(tr, ccd, rng, n_stars=9)
        _write_synthetic_star_ldac(te, ccd, rng, n_stars=2)
        train_paths.append(str(tr))
        reserve_paths.append(str(te))

    out_psf = stage_dir / "psfex_runner/output"
    summary = run_standalone_rung2_exposure(
        train_paths=train_paths,
        reserve_paths=reserve_paths,
        out_psf_dir=str(out_psf),
        prior_mode="stack5",
        backend="cpu",
    )
    assert summary["status"] == "no_valid_ccds"
    assert summary["n_regularized"] == 0
    (stage_dir / "psfex_reg_runner/output/psfex_reg_summary.json").write_text(
        json.dumps(summary)
    )

    for ccd, te_path in zip((5, 22), reserve_paths):
        psf_file = out_psf / f"star_split_ratio_90-{exp_id}-{ccd}.psf"
        assert psf_file.is_file()
        with fits.open(psf_file) as hdul:
            assert hdul[1].header["ACCEPTED"] == 0
            assert hdul[1].header["PSFREG_P"] == "stack5"
        assert (
            psfex_interp.evaluate_psfex(
                str(psf_file),
                np.array([[1000.0, 2000.0]]),
                star_thresh=22,
                chi2_thresh=2,
            )
            == psfex_interp.NOT_ENOUGH_STARS
        )
        log_path = stage_dir / "psfex_interp_runner/logs" / f"process-{exp_id}-{ccd}.log"
        logger = logging.getLogger(f"test_too_few_{ccd}")
        logger.handlers.clear()
        logger.setLevel(logging.INFO)
        fh = logging.FileHandler(log_path)
        logger.addHandler(fh)
        try:
            interp = PSFExInterpolator(
                str(psf_file),
                te_path,
                str(stage_dir / "psfex_interp_runner/output"),
                f"-{exp_id}-{ccd}",
                logger,
                pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
                star_thresh=22,
                chi2_thresh=2,
            )
            interp.process_validation(psfex_cat_path=None)
        finally:
            logger.removeHandler(fh)
            fh.close()
    assert list((stage_dir / "psfex_interp_runner/output").glob("validation_psf-*.fits")) == []

    monkeypatch.setenv("SP_PSF", "fitted")
    monkeypatch.setenv("SP_PSFEX_REG_PRIOR", "stack5")
    manifest, ok = completeness.build_manifest("exp_psf", exp_dir, exp_id)
    assert ok
    assert manifest["status"] == "warn"
    assert manifest["runners"]["psfex_interp_runner"]["found"] == 0
    (exp_dir / "manifests").mkdir(parents=True, exist_ok=True)
    (exp_dir / "manifests/exp_psf.json").write_text(json.dumps(manifest))

    reasons = persist_exp.no_usable_psf(exp_dir)
    assert reasons is not None
    assert any("Not enough stars" in r for r in reasons)

    products = tmp_path / "products"
    persist_manifest = products / "exp" / exp_id[:2] / exp_id / "manifests/exp_persist.json"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "persist_exp.py",
            "--exp-dir", str(exp_dir),
            "--exp", exp_id,
            "--dest", str(products / "exp" / exp_id[:2] / exp_id / "psf"),
            "--manifest", str(persist_manifest),
        ],
    )
    persist_exp.main()
    pbody = json.loads(persist_manifest.read_text())
    assert pbody["no_usable_psf"] == reasons

    headers = allocation.psf_headers(products)
    assert set(headers) == {f"{exp_id}-5", f"{exp_id}-22"}
    gate = allocation.psf_gate(
        headers,
        Path("workflow/config/cfis/config_tile_PiViVi_fitted.ini"),
    )
    assert gate["declined"] == {
        f"{exp_id}-5": "not_enough_stars",
        f"{exp_id}-22": "not_enough_stars",
    }

    # Tile with a second good exposure continues and records the dropped one.
    good_exp = "2236654"
    good_dir = tmp_path / "exp" / good_exp[:2] / good_exp
    (good_dir / "manifests").mkdir(parents=True, exist_ok=True)
    (good_dir / "manifests/exp_psf.json").write_text(
        json.dumps({
            "status": "complete",
            "runners": {"psfex_interp_runner": {"found": 40, "expect": 40, "warn": True}},
            "failures": [],
        })
    )
    idx_db = tmp_path / "index.sqlite"
    with sqlite3.connect(idx_db) as con:
        con.execute("CREATE TABLE tile_exposures (tile_id, exp_id)")
        con.executemany(
            "INSERT INTO tile_exposures VALUES (?, ?)",
            [("100.200", exp_id), ("100.200", good_exp), ("100.201", exp_id)],
        )
    forest_two = tmp_path / "forest_two"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "build_forest.py",
            "--tile", "100.200",
            "--run-dir", str(tmp_path),
            "--index", str(idx_db),
            "--forest", str(forest_two),
        ],
    )
    build_forest.main()
    assert json.loads((forest_two / "exposures_without_psf.json").read_text()) == {
        exp_id: reasons
    }

    # Tile whose only exposure was dropped ends loudly with the reason.
    forest_one = tmp_path / "forest_one"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "build_forest.py",
            "--tile", "100.201",
            "--run-dir", str(tmp_path),
            "--index", str(idx_db),
            "--forest", str(forest_one),
        ],
    )
    with pytest.raises(SystemExit, match="no exposure has a usable PSF.*Not enough stars"):
        build_forest.main()

    # Empty star catalogues (0 rows) also emit ACCEPTED=0 .psf files instead of crashing.
    empty_dir = tmp_path / "empty_exp"
    empty_dir.mkdir()
    empty_tr = empty_dir / f"star_split_ratio_90-{exp_id}-5.fits"
    _write_synthetic_star_ldac(empty_tr, 5, rng, n_stars=0)
    empty_psf = tmp_path / "empty_psf"
    empty_summary = run_standalone_rung2_exposure(
        train_paths=[str(empty_tr)],
        reserve_paths=[],
        out_psf_dir=str(empty_psf),
        prior_mode="stack5",
        backend="cpu",
    )
    assert empty_summary["status"] == "no_valid_ccds"
    with fits.open(empty_psf / f"star_split_ratio_90-{exp_id}-5.psf") as hdul:
        assert hdul[1].header["ACCEPTED"] == 0


class _Log:
    def __init__(self):
        self.lines = []

    def info(self, msg, *args):
        self.lines.append(msg)

    warning = info


@pytest.mark.parametrize("key, source, with_colour", [
    ("GAIA_COLOUR_CAT", "gaia_colour_cat {path}", True),
    (None, "none: every star has the mean UNIONS star's colour", False),
])
def test_the_exposure_log_names_the_star_colour_source(tmp_path, key, source, with_colour):
    rng = np.random.default_rng(7)
    paths = []
    for ccd in (5, 22):
        for ratio, n in ((90, 32), (10, 8)):
            paths.append(tmp_path / f"star_split_ratio_{ratio}-2236653-{ccd}.fits")
            _write_synthetic_star_ldac(paths[-1], ccd, rng, n_stars=n)
    stars = [fits.getdata(p, 2) for p in paths]
    table = tmp_path / "gaia_colours.npz"
    np.savez(table, ra=np.concatenate([s["XWIN_WORLD"] for s in stars]),
             dec=np.concatenate([s["YWIN_WORLD"] for s in stars]),
             bp_rp=np.full(sum(map(len, stars)), 1.2))
    config = CustomParser()
    config.read_dict({"PSFEX_REG_RUNNER": {
        "PRIOR_MODE": "stack5", "OUTPUT_PSF_DIR": str(tmp_path / "psf"), "BACKEND": "cpu",
        **({key: str(table)} if key else {})}})
    log = _Log()
    pairs = np.array([str(p) for p in paths], dtype=object).reshape(2, 2)
    psfex_reg_runner(pairs, {"output": str(tmp_path)}, "", config,
                     "PSFEX_REG_RUNNER", log)
    (line,) = [m for m in log.lines if m.startswith("PSF stars' colours from")]
    assert source.format(path=table) in line
    assert ("(0 stars with a colour)" in line) is not with_colour
    summary = json.loads((tmp_path / "psfex_reg_summary.json").read_text())
    assert summary["star_colour_source"] == source.format(path=table)


def test_a_ccd_past_the_edge_of_the_gaia_colours_keeps_its_validation(tmp_path):
    """The fit reads the colours of the whole exposure and refuses a table that
    misses it; one CCD of it off the table validates without star colours."""
    from shapepipe.modules.jax_psf_package.pipeline import run_standalone_rung2_exposure

    rng = np.random.default_rng(7)
    train, reserve = (tmp_path / f"star_split_ratio_{r}-2236653-5.fits" for r in (90, 10))
    _write_synthetic_star_ldac(train, 5, rng, n_stars=40)
    _write_synthetic_star_ldac(reserve, 5, rng, n_stars=8)
    elsewhere = tmp_path / "gaia_colours.npz"
    np.savez(elsewhere, ra=np.array([250.0]), dec=np.array([10.0]), bp_rp=np.array([1.2]))
    fit = dict(train_paths=[str(train)], reserve_paths=[str(reserve)],
               out_psf_dir=str(tmp_path / "psf"), prior_mode="stack5", backend="cpu")
    with pytest.raises(ValueError, match="no rows inside the exposure footprint"):
        run_standalone_rung2_exposure(**fit, gaia_cat=str(elsewhere))
    run_standalone_rung2_exposure(**fit)
    log = _Log()
    PSFExInterpolator(
        str(tmp_path / "psf" / f"{train.stem}.psf"), str(reserve), str(tmp_path),
        "-2236653-5", log, pos_params=["XWIN_IMAGE", "YWIN_IMAGE"], star_thresh=12,
        chi2_thresh=5, gaia_cat=str(elsewhere),
    ).process_validation(psfex_cat_path=None)
    assert any("no rows inside the CCD footprint" in m for m in log.lines)
    assert len(fits.getdata(tmp_path / "validation_psf-2236653-5.fits", 2)) == 8


def test_sky_left_in_the_stamps_does_not_change_a_held_out_stars_size(tmp_path):
    """The fit takes a star's leftover sky off and validation takes off the same."""
    from shapepipe.modules.jax_psf_package.pipeline import run_standalone_rung2_exposure

    rng = np.random.default_rng(11)
    names = {r: f"star_split_ratio_{r}-2236653-5.fits" for r in (90, 10)}
    for r, n in ((90, 40), (10, 8)):
        _write_synthetic_star_ldac(tmp_path / names[r], 5, rng, n_stars=n)
    size = {}
    for level in (0.0, 6.0):
        out = tmp_path / f"sky{level:.0f}"
        out.mkdir()
        for name in names.values():
            with fits.open(tmp_path / name) as hdul:
                hdul[2].data["VIGNET"] = hdul[2].data["VIGNET"] + level
                hdul.writeto(out / name)
        run_standalone_rung2_exposure(
            train_paths=[str(out / names[90])], reserve_paths=[str(out / names[10])],
            out_psf_dir=str(out / "psf"), prior_mode="stack5", backend="cpu")
        PSFExInterpolator(
            str(out / "psf" / names[90].replace(".fits", ".psf")), str(out / names[10]),
            str(out), "-2236653-5", _Log(), pos_params=["XWIN_IMAGE", "YWIN_IMAGE"],
            star_thresh=12, chi2_thresh=5,
        ).process_validation(psfex_cat_path=None)
        cat = fits.getdata(out / "validation_psf-2236653-5.fits", 2)
        size[level] = np.array([cat["HSM_T_STAR"], cat["HSM_T_PSF"]])
    np.testing.assert_allclose(size[6.0], size[0.0], rtol=3e-4)


def test_each_star_gets_its_own_sky_back(tmp_path):
    """By position, whatever the order; the median for a star the fit did not
    read; masked pixels stay masked; a model without the table changes nothing."""
    from shapepipe.modules.psfex_interp_package.psfex_interp import without_star_sky

    pos = np.array([[100.3, 200.1], [900.7, 50.2], [1500.0, 4000.0], [7.0, 7.0]])
    table = np.column_stack([pos[[2, 0, 1]], [3.0, 1.0, 2.0]])
    vignets = np.full((4, 5, 5), 10.0, np.float32)
    vignets[:, 0, 0] = -1e30
    psf, bare = tmp_path / "a.psf", tmp_path / "b.psf"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(table, name="STAR_SKY")]).writeto(psf)
    fits.HDUList([fits.PrimaryHDU()]).writeto(bare)
    out = without_star_sky(vignets, pos, psf)
    np.testing.assert_allclose(out[:, 2, 2], [9.0, 8.0, 7.0, 8.0])
    np.testing.assert_array_equal(out[:, 0, 0], vignets[:, 0, 0])
    np.testing.assert_array_equal(without_star_sky(vignets, pos, bare), vignets)


def test_the_stars_of_two_exposures_are_refused():
    from shapepipe.modules.jax_psf_package.data import load_exposure_from_files

    with pytest.raises(ValueError, match="3141866, 3141867"):
        load_exposure_from_files(
            ["star_split_ratio_90-3141866-0.fits", "star_split_ratio_90-3141867-1.fits"], [])
