"""Regression tests for the five latent defects tracked in #959."""

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import numpy.testing as npt
import pytest
from astropy.io import fits

from shapepipe.modules.merge_starcat_package.merge_starcat import (
    MergeStarCatSetools,
)
from shapepipe.utilities.field_corners_extractor import FieldCornersExtractor

REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_script(name):
    path = REPO_ROOT / "scripts" / "python" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"_{name}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_setools_get_ellipticity_divides_chi_by_two_and_rejects_bad_type():
    """get_ellipticity tests ``typ``, dividing chi by 2 and reporting invalid ``typ``."""
    m11 = np.array([0.25])
    m20 = np.array([2.0])
    m02 = np.array([1.0])

    c1, c2 = MergeStarCatSetools.get_ellipticity(m11, m20, m02, "chi")
    # chi = (m20 - m02 + 2i m11) / (m20 + m02), then divided by 2
    npt.assert_allclose(c1, [(2.0 - 1.0) / 3.0 / 2.0])
    npt.assert_allclose(c2, [(2.0 * 0.25) / 3.0 / 2.0])

    with pytest.raises(ValueError, match="badtype"):
        MergeStarCatSetools.get_ellipticity(m11, m20, m02, "badtype")


def _write_setools_starcat(path, n_rows, x_offset):
    cols = [
        fits.Column(
            name="XWIN_IMAGE",
            format="D",
            array=np.arange(n_rows, dtype=float) + x_offset,
        ),
        fits.Column(
            name="YWIN_IMAGE", format="D", array=np.arange(n_rows, dtype=float) + 1.0
        ),
        fits.Column(
            name="XWIN_WORLD", format="D", array=np.linspace(10.0, 11.0, n_rows)
        ),
        fits.Column(
            name="YWIN_WORLD", format="D", array=np.linspace(20.0, 21.0, n_rows)
        ),
        fits.Column(
            name="X2WIN_IMAGE", format="D", array=np.full(n_rows, 2.0 + x_offset)
        ),
        fits.Column(name="Y2WIN_IMAGE", format="D", array=np.full(n_rows, 1.0)),
        fits.Column(
            name="XYWIN_IMAGE", format="D", array=np.full(n_rows, 0.1 * x_offset)
        ),
        fits.Column(
            name="FLUX_RADIUS", format="E", array=np.full(n_rows, 2.5, dtype=np.float32)
        ),
        fits.Column(
            name="FLAGS_WIN", format="I", array=np.zeros(n_rows, dtype=np.int16)
        ),
        fits.Column(
            name="IMAFLAGS_ISO", format="I", array=np.zeros(n_rows, dtype=np.int16)
        ),
        fits.Column(
            name="MAG_WIN", format="E", array=np.full(n_rows, 18.0, dtype=np.float32)
        ),
        fits.Column(
            name="SNR_WIN", format="E", array=np.full(n_rows, 50.0, dtype=np.float32)
        ),
    ]
    fits.HDUList(
        [fits.PrimaryHDU(), fits.ImageHDU(), fits.BinTableHDU.from_columns(cols)]
    ).writeto(path)


def test_setools_merge_starcat_stacks_ellipticities_across_inputs(tmp_path):
    """MergeStarCatSetools stacks EPS1/EPS2/CHI1/CHI2 across every input catalogue."""
    cat1 = tmp_path / "starcat-1234567-0.fits"
    cat2 = tmp_path / "starcat-1234567-1.fits"
    _write_setools_starcat(cat1, 2, x_offset=1.0)
    _write_setools_starcat(cat2, 3, x_offset=2.0)

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    merger = MergeStarCatSetools(
        input_file_list=[[str(cat1)], [str(cat2)]],
        output_dir=str(out_dir),
        w_log=SimpleNamespace(info=lambda msg: None),
        hdu_table=2,
    )
    merger.process()

    with fits.open(out_dir / "full_starcat-0000000.fits") as hdul:
        data = hdul[2].data
        assert len(data["X"]) == 5
        assert len(data["EPS1"]) == 5
        assert len(data["EPS2"]) == 5
        assert len(data["CHI1"]) == 5
        assert len(data["CHI2"]) == 5
        # First two rows come from cat1 (m20=3, m02=1, m11=0.1), last three from cat2 (m20=4, m02=1, m11=0.2)
        c1_first, _ = MergeStarCatSetools.get_ellipticity(
            np.array([0.1]), np.array([3.0]), np.array([1.0]), "chi"
        )
        c1_second, _ = MergeStarCatSetools.get_ellipticity(
            np.array([0.2]), np.array([4.0]), np.array([1.0]), "chi"
        )
        npt.assert_allclose(data["CHI1"][:2], c1_first[0])
        npt.assert_allclose(data["CHI1"][2:], c1_second[0])


def test_breakdown_grid_make_arms_uses_gamma():
    """Injected shear arms scale with the requested --gamma."""
    mod = _load_script("run_breakdown_grid")
    arms = mod.make_arms(0.05)
    assert arms["g1p"] == ((0.05, 0.0), (0.0, 0.0))
    assert arms["g1m"] == ((-0.05, 0.0), (0.0, 0.0))
    assert arms["g2p"] == ((0.0, 0.05), (0.0, 0.0))
    assert arms["g2m"] == ((0.0, -0.05), (0.0, 0.0))


def test_create_final_cat_single_action_returns_1_when_id_missing(tmp_path):
    """single_action('check') returns 1 for an absent ID and 0 for a present ID."""
    mod = _load_script("create_final_cat")
    cat_path = tmp_path / "merged.hdf5"
    with h5py.File(cat_path, "w") as f:
        p = f.create_group("patches").create_group("P1")
        p.create_dataset("123.456", data=np.zeros(1))

    assert (
        mod.single_action(
            {"single_op": "check", "merged_cat_path": str(cat_path), "ID": "123.456"}
        )
        == 0
    )
    assert (
        mod.single_action(
            {"single_op": "check", "merged_cat_path": str(cat_path), "ID": "999.999"}
        )
        == 1
    )


def test_field_corners_extractor_resume_ignores_incomplete_rows(tmp_path):
    """get_done_ccds ignores truncated/incomplete rows and keeps complete ones."""
    out = tmp_path / "corners.txt"
    out.write_text(
        "1000001-0  10.00000  10.10000  10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
        "1000001-1  10.00000  10.10000\n"
        "1000001-2  10.00000  bad       10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
        "1000001-3  10.00000  nan       10.10000  10.00000  20.00000  20.00000  20.10000  20.10000\n"
    )
    extractor = FieldCornersExtractor()
    extractor._params["output_file"] = str(out)
    extractor._params["verbose"] = False

    assert extractor.get_done_ccds() == {"1000001-0"}
