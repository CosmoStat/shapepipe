"""The run's star catalogue, from the exposures' archives: persist_exp.py and
merge_star_cat.py, run as the rules run them."""

import importlib.util
import json
import logging
import sqlite3
import subprocess
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits

from shapepipe.modules.merge_starcat_package.merge_starcat import MergeStarCatPSFEX

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = REPO_ROOT / "workflow" / "scripts"
EXP = "2605805"


def _load(name):
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(f"_{name}",
                                                      SCRIPTS / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(SCRIPTS))
    return module


merge = _load("merge_star_cat")
persist = _load("persist_exp")


def _run(name, *args):
    run = subprocess.run([sys.executable, str(SCRIPTS / f"{name}.py"),
                          *map(str, args)], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return run.stdout


def _validation(path, value, columns=(*merge.COLUMNS, *merge.GALAXY_PSF_MISSING)):
    """A PSFEx-shaped validation table: the rows live in HDU 2."""
    cols = [fits.Column(name=c, format="I" if "FLAG" in c else "E",
                        array=[value, value]) for c in columns]
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(),
                  fits.BinTableHDU.from_columns(cols)]).writeto(
        path, overwrite=True)


def test_validation_writer_emits_star_keys(monkeypatch, tmp_path):
    from shapepipe.modules.psfex_interp_package import psfex_interp as mod

    saved = {}

    class Output:
        def __init__(self, *args, **kwargs):
            pass

        def save_as_fits(self, data, **kwargs):
            saved.update(data)

    monkeypatch.setattr(mod.file_io, "FITSCatalogue", Output)
    monkeypatch.setattr(mod, "_hsm_columns", lambda *args: {})
    writer = mod.PSFExInterpolator.__new__(mod.PSFExInterpolator)
    writer._output_path_validation = str(tmp_path / "validation_psf")
    writer._img_number = "-02605805-12"
    writer._galcat_path = "input.fits"
    writer.psf_shapes = writer.star_shapes = None
    writer.galaxy_psf_shapes = writer.galaxy_zeroflux_psf_shapes = None
    writer._write_output_validation({"NUMBER": np.array([9, 20])})
    assert list(saved["EXP_ID"]) == ["02605805", "02605805"]
    assert list(saved["CCD_NB"]) == [12, 12]
    assert list(saved["SOURCE_ORDINAL"]) == [0, 1]


def test_star_key_unique(tmp_path):
    """Persist and merge two exposures, with two CCDs each, including leading zeros."""
    all_rows = []
    sources = []
    for exp in ("02605805", "2605806"):
        store = tmp_path / "scratch" / exp
        for ccd in (3, 12):
            src = (store / "output" / persist.RUN_NAME / "psfex_interp_runner"
                   / "output" / f"validation_psf-{exp}-{ccd}.fits")
            _validation(src, 0.25)
            sources.append([str(src)])
        dest = tmp_path / "exp" / exp[:2] / exp / "psf"
        manifest = dest.parent / "manifests" / "exp_persist.json"
        _run("persist_exp", "--exp-dir", store, "--exp", exp, "--dest", dest,
             "--manifest", manifest)
        all_rows.append(merge.read_exposure(exp, dest / f"{exp}.tar"))
    rows = np.concatenate(all_rows)
    assert {"EXP_ID", "CCD_NB", "SOURCE_ORDINAL"} <= set(rows.dtype.names)
    keys = [(exp.decode(), int(ccd), int(ordinal)) for exp, ccd, ordinal in
            zip(rows["EXP_ID"], rows["CCD_NB"], rows["SOURCE_ORDINAL"])]
    assert len(keys) == len(set(keys)) == 8
    assert set(keys) == {(exp, ccd, ordinal) for exp in ("02605805", "2605806")
                         for ccd in (3, 12) for ordinal in (0, 1)}

    MergeStarCatPSFEX(sources, str(tmp_path), logging.getLogger(__name__)).process()
    with fits.open(tmp_path / "full_starcat-0000000.fits") as hdul:
        flat = hdul[1].data
        assert len(flat) == len(keys)
        flat_keys = {(str(exp).strip(), int(ccd), int(ordinal)) for exp, ccd, ordinal
                     in zip(flat["EXP_ID"], flat["CCD_NB"], flat["SOURCE_ORDINAL"])}
    assert flat_keys == set(keys)


def test_stars_without_a_recorded_galaxy_psf_merge_as_unmeasured(tmp_path):
    """One CCD's validation file has the galaxies' PSF and another's has not:
    both merges keep every star, with NaN moments and flag 1 where it has not."""
    sources = []
    with tarfile.open(tmp_path / f"{EXP}.tar", "w") as tar:
        for ccd, columns in ((3, {"columns": merge.COLUMNS}), (12, {})):
            path = tmp_path / f"validation_psf-{EXP}-{ccd}.fits"
            _validation(path, 0, **columns)
            tar.add(path, path.name)
            sources.append([str(path)])
    MergeStarCatPSFEX(sources, str(tmp_path), logging.getLogger(__name__)).process()
    with fits.open(tmp_path / "full_starcat-0000000.fits") as hdul:
        flat = hdul[1].data
    for rows in (merge.read_exposure(EXP, tmp_path / f"{EXP}.tar"), flat):
        without = np.asarray(rows["CCD_NB"]).astype(int) == 3
        assert len(rows) == 4 and without.sum() == 2
        for col, missing in merge.GALAXY_PSF_MISSING.items():
            np.testing.assert_array_equal(rows[col][without], missing)
            np.testing.assert_array_equal(rows[col][~without], 0)
        np.testing.assert_array_equal(rows["HSM_G1_PSF"], 0)


def _ldac(path, **columns):
    """A FITS_LDAC catalogue: the star rows live in LDAC_OBJECTS."""
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = [fits.Column(n, "J" if np.asarray(a).dtype.kind == "i" else "E", array=a)
            for n, a in columns.items()]
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(
        [fits.Column("Field Header Card", "80A", array=[""])], name="LDAC_IMHEAD"),
        fits.BinTableHDU.from_columns(cols, name="LDAC_OBJECTS")]
                 ).writeto(path, overwrite=True)


def test_psfex_catalogue_gets_the_stars_photometry(tmp_path):
    """SNR_WIN and MAG_AUTO follow SOURCE_NUMBER into the input catalogue."""
    from shapepipe.modules.psfex_package.psfex_script import add_star_photometry

    stars, out = tmp_path / "stars.fits", tmp_path / "psfex_cat.cat"
    _ldac(stars, SNR_WIN=[10., 20., 30.], MAG_AUTO=[21., 20., 19.])
    _ldac(out, SOURCE_NUMBER=[3, 1], SNR_PSF=[300., 100.])
    add_star_photometry(str(out), str(stars))
    with fits.open(out) as hdul:
        assert [h.name for h in hdul] == ["PRIMARY", "LDAC_IMHEAD", "LDAC_OBJECTS"]
        rows = hdul[2].data
        assert list(rows["SNR_PSF"]) == [300, 100]
        assert list(rows["SNR_WIN"]) == [30, 10]
        assert list(rows["MAG_AUTO"]) == [19, 21]


def test_star_fit_in_psf_merges_without_psfex_cat_and_rebuilds_precision(tmp_path):
    """A standalone pixel-PSF tar with *.psf (carrying STAR_FIT) and no psfex_cat
    populates psfex_stars/<exp> with sky coordinates, fit values, LOO shifts, and
    sf_* kernel attributes sufficient to rebuild (P, u) directly from the HDF5."""
    from shapepipe.modules.psfex_reg_package import star_fit as sf_fit

    db = tmp_path / "index.sqlite"
    with sqlite3.connect(db) as con:
        con.execute("CREATE TABLE exposures(exp_id TEXT, name TEXT)")
        con.execute("INSERT INTO exposures VALUES (?, ?)", (EXP, EXP + "p"))
    snapshot = tmp_path / "snapshot.json"
    snapshot.write_text(json.dumps({"head": "abc", "branch": "edge", "dirty": True,
                                    "dirty_files": [" M x"], "taken_at": "now"}))

    run = tmp_path / "scratch" / EXP / "output" / persist.RUN_NAME
    p_sh = np.array([-6.0, -7.0, -8.5, -4.6, np.log(20.0), 0.1, -0.05])
    p_sz = np.array([-3.8, -9.2, -5.8, -3.1, np.log(25.0), 0.05, 0.02])
    meta = sf_fit.make_kernel_meta(
        kernel="aniso_exp",
        p_shape=p_sh,
        p_size=p_sz,
        has_reserve=False,
        n_stars=6,
        shared_optics=False,
    )
    psf_paths = []
    for ccd in (4, 22):
        _validation(
            run / "psfex_interp_runner/output" / f"validation_psf-{EXP}-{ccd}.fits",
            0.5,
        )
        psf_p = run / "psfex_runner/output" / f"star_split_ratio_100-{EXP}-{ccd}.psf"
        psf_p.parent.mkdir(parents=True, exist_ok=True)
        tbl = sf_fit.make_star_fit_table(
            x=np.array([400.0, 1000.0, 1600.0]),
            y=np.array([800.0, 2300.0, 3800.0]),
            ra=np.array([144.1, 144.2, 144.3]) + 0.01 * ccd,
            dec=np.array([60.1, 60.2, 60.3]),
            snr=np.array([80.0, 120.0, 200.0]),
            mag=np.array([20.5, 19.8, 19.1]),
            y_val=np.array([[0.01, -0.005, 0.02], [-0.01, 0.004, -0.01], [0.002, 0.008, 0.005]]),
            n_var=np.full((3, 3), 1e-4),
            loo_shift=np.array([[-0.002, 0.001, -0.003], [0.002, -0.001, 0.001], [0.0, -0.002, -0.001]]),
        )
        hdul = fits.HDUList([fits.PrimaryHDU()])
        sf_fit.write_star_fit(hdul, tbl, meta, ccd)
        hdul.writeto(psf_p, overwrite=True)
        psf_paths.append(psf_p)

    dest = tmp_path / "exp" / EXP[:2] / EXP / "psf"
    _run("persist_exp", "--exp-dir", tmp_path / "scratch" / EXP, "--exp", EXP,
         "--dest", dest, "--manifest", dest.parent / "manifests/exp_persist.json",
         "--pattern", "psf_model")
    out = tmp_path / "stars.h5"
    _run("merge_star_cat", "--products-dir", tmp_path, "--index-db", db,
         "--output", out, "--snapshot-json", snapshot)

    with h5py.File(out, "r") as f:
        dset = f[f"psfex_stars/{EXP}"]
        rows = dset[:]
        attrs = dict(dset.attrs)
        assert f.attrs["code_head"] == "abc" and f.attrs["n_exposures"] == 1
        assert list(f[f"exposures/{EXP}"]["CCD_NB"]) == [22, 22, 4, 4]
    assert len(rows) == 6
    assert np.isnan(rows["SNR_PSF"]).all()
    assert np.all(np.isfinite(rows["RA"])) and np.all(np.isfinite(rows["DEC"]))
    assert attrs["sf_kernel"] == "aniso_exp"
    np.testing.assert_allclose(attrs["sf_p_shape"], p_sh)
    np.testing.assert_allclose(attrs["sf_p_size"], p_sz)
    assert bool(attrs["sf_has_reserve"]) is False

    # Rebuild (P, u) directly from HDF5 dataset + attrs and compare against .psf files.
    P_h5, u_h5 = sf_fit.rebuild_exposure_precision(rows, attrs)
    stars_psf, meta_psf = sf_fit.read_star_fit_exposure(psf_paths)
    # Match order (merge sorts filenames lexicographically: 22 before 4; read_star_fit_exposure sorts by int CCD: 4 before 22).
    order = np.argsort(rows["CCD_NB"], kind="stable")
    P_psf, u_psf = sf_fit.rebuild_exposure_precision(stars_psf, meta_psf)
    np.testing.assert_allclose(P_h5[:, order][:, :, order], P_psf, rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose(u_h5[:, order], u_psf, rtol=1e-11, atol=1e-11)
