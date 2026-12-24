"""The committed PSF star selection, run through SETools."""

from pathlib import Path

import numpy as np
import pytest

from shapepipe.modules.setools_package.setools import SETools

CONFIG_DIR = Path(__file__).resolve().parents[2] / "workflow/config/cfis"
CONFIG = CONFIG_DIR / "star_selection.setools"
HSM_GAIA = CONFIG_DIR / "star_selection_hsm_gaia.setools"
HSM_GAIA_DR4 = CONFIG_DIR / "star_selection_hsm_gaia_dr4.setools"
GAIA_SINGLE = CONFIG_DIR / "star_selection_gaia_single.setools"
LOCUS_GAIA_DR4 = CONFIG_DIR / "star_selection_locus_gaia_dr4.setools"


@pytest.fixture(params=[CONFIG, HSM_GAIA, HSM_GAIA_DR4, LOCUS_GAIA_DR4, GAIA_SINGLE], ids=lambda p: p.stem)
def selection(request):
    """Each committed PSF star selection keeps the stars on the locus."""
    return request.param


class _NullLogger:
    def info(self, *_args, **_kwargs):
        pass


def _catalogue(fwhm_arcsec, rng):
    """SExtractor-like catalogue of Gaussian sources with these FWHMs."""
    pixel_scale = rng.uniform(0.185, 0.188, fwhm_arcsec.size)
    fwhm_image = fwhm_arcsec / pixel_scale * rng.normal(1, 0.01, fwhm_arcsec.size)
    # Windowed size T = 2 sigma^2 of a Gaussian with that FWHM.
    sigma = fwhm_image / (2 * np.sqrt(2 * np.log(2)))
    size = 2 * sigma ** 2
    vsize = 31
    grid = np.arange(vsize, dtype=float) - vsize // 2
    rr2 = grid[:, None] ** 2 + grid[None, :] ** 2
    vignets = (
        1e4 * np.exp(-0.5 * rr2[None, :, :] / (sigma[:, None, None] ** 2))
        + rng.normal(0.0, 1.0, (fwhm_image.size, vsize, vsize))
    )

    catalogue = np.zeros(
        fwhm_image.size,
        dtype=[
            ("FWHM_IMAGE", "f8"),
            ("FWHM_WORLD", "f8"),
            ("X2WIN_IMAGE", "f8"),
            ("Y2WIN_IMAGE", "f8"),
            ("MAG_AUTO", "f8"),
            ("SNR_WIN", "f8"),
            ("FLAGS", "i4"),
            ("IMAFLAGS_ISO", "i4"),
            ("MASK_EXT", "i4"),
            ("X_IMAGE", "f8"),
            ("Y_IMAGE", "f8"),
            ("XWIN_WORLD", "f8"),
            ("YWIN_WORLD", "f8"),
            ("VIGNET", "f8", (vsize, vsize)),
        ],
    )
    catalogue["FWHM_IMAGE"] = fwhm_image
    catalogue["FWHM_WORLD"] = fwhm_image * pixel_scale / 3600.0
    catalogue["X2WIN_IMAGE"] = catalogue["Y2WIN_IMAGE"] = size / 2
    catalogue["MAG_AUTO"] = rng.uniform(19.0, 20.5, fwhm_image.size)
    catalogue["SNR_WIN"] = 10 ** (-0.4 * (catalogue["MAG_AUTO"] - 24.5))
    catalogue["X_IMAGE"] = rng.uniform(0, 2048, fwhm_image.size)
    catalogue["Y_IMAGE"] = rng.uniform(0, 4612, fwhm_image.size)
    catalogue["XWIN_WORLD"] = 150.0 + catalogue["X_IMAGE"] * 0.187 / 3600.0
    catalogue["YWIN_WORLD"] = 30.0 + catalogue["Y_IMAGE"] * 0.187 / 3600.0
    catalogue["VIGNET"] = vignets
    return catalogue, size


def _run(catalogue, tmp_path, monkeypatch, gaia_ra=(), gaia_dec=(), config=CONFIG):
    cat_file = tmp_path / "gaia_binaries.npz"
    np.savez(
        cat_file,
        ra=np.asarray(gaia_ra, dtype=np.float64),
        dec=np.asarray(gaia_dec, dtype=np.float64),
    )
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(cat_file))
    tools = SETools(catalogue, str(tmp_path), "-test", str(config), cat_file=False)
    try:
        tools.process(_NullLogger())
    finally:
        tools._config_file.close()
    return tools.mask["star_selection"]


def test_star_selection_keeps_stars_beside_more_numerous_galaxies(tmp_path, monkeypatch, selection):
    """0.75" stars are selected; more numerous 2" galaxies are not.

    The locus is the lowest distinct size peak, so the galaxies' taller peak
    does not take it, and the STAT block reports the locus size used.
    """
    n_star, n_gal = 30, 40
    catalogue, size = _catalogue(
        np.r_[np.full(n_star, 0.75), np.full(n_gal, 2.0)],
        np.random.default_rng(1),
    )

    selected = _run(catalogue, tmp_path, monkeypatch, config=selection)

    np.testing.assert_array_equal(selected, np.arange(catalogue.size) < n_star)
    stats = dict(
        line.split(" = ")
        for line in (tmp_path / "stat/star_stat.txt").read_text().splitlines()
        if " = " in line
    )
    assert int(stats["Nb stars"]) == n_star
    locus = float(stats["Locus windowed size at mag 19 (pix^2)"])
    assert abs(locus / np.median(size[:n_star]) - 1) < 0.05


def _crowded_ccd(ext_fwhm, mask_ext):
    """30 stars at 0.75" and 60 compact extended sources at ``ext_fwhm``.

    The extended sources outnumber the stars, as M33's HII regions and
    clusters do on its CCDs; ``mask_ext`` is their MASK_EXT value.
    """
    n_star, n_ext = 30, 60
    catalogue, _ = _catalogue(
        np.r_[np.full(n_star, 0.75), np.full(n_ext, ext_fwhm)],
        np.random.default_rng(2),
    )
    catalogue["MASK_EXT"][n_star:] = mask_ext
    return catalogue, np.arange(catalogue.size) < n_star


def test_distinct_extended_sources_do_not_take_the_locus(tmp_path, monkeypatch, selection):
    """Extended sources forming their own larger peak stay out, unmasked."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=1.05, mask_ext=0)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


def test_extended_sources_on_the_locus_pass_without_the_manual_mask(tmp_path, monkeypatch, selection):
    """Extended sources barely larger than the stars sit inside the band."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.77, mask_ext=0)
    assert _run(catalogue, tmp_path, monkeypatch, config=selection).all()


def test_manual_mask_removes_extended_sources_from_the_sample(tmp_path, monkeypatch, selection):
    """MASK_EXT != 0 keeps them out of the PSF star sample."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.77, mask_ext=1)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


def test_masked_sources_do_not_place_the_locus(tmp_path, monkeypatch, selection):
    """Masked sources smaller than the stars would be the lowest distinct peak;
    the veto leaves the locus on the stars."""
    catalogue, is_star = _crowded_ccd(ext_fwhm=0.62, mask_ext=1)
    np.testing.assert_array_equal(_run(catalogue, tmp_path, monkeypatch, config=selection), is_star)


@pytest.mark.parametrize("empty_file", [False, True])
def test_no_gaia_binary_vetoes_no_star(tmp_path, monkeypatch, empty_file):
    """`none`, which the workflow exports for a data run that names no catalogue,
    and a simulation's catalogue without entries."""
    from shapepipe.pipeline.str_handler import gaia_binary

    path = tmp_path / "binaries.npz"
    np.savez(path, ra=np.zeros(0), dec=np.zeros(0))
    monkeypatch.setenv("SP_GAIA_BINARY_CAT", str(path) if empty_file else "none")
    np.testing.assert_array_equal(gaia_binary(np.zeros(3), np.zeros(3)), [0, 0, 0])


def test_gaia_binary_veto_removes_locus_star(tmp_path, monkeypatch):
    """A star on the locus within 1 arcsec of a Gaia binary is rejected."""
    catalogue, _ = _catalogue(np.full(20, 0.75), np.random.default_rng(3))
    selected = _run(
        catalogue,
        tmp_path,
        monkeypatch,
        gaia_ra=[catalogue["XWIN_WORLD"][0]],
        gaia_dec=[catalogue["YWIN_WORLD"][0]],
        config=HSM_GAIA,
    )
    expected = np.ones(20, dtype=bool)
    expected[0] = False
    np.testing.assert_array_equal(selected, expected)


@pytest.mark.parametrize("dr4_config", [HSM_GAIA_DR4, LOCUS_GAIA_DR4], ids=lambda p: p.stem)
def test_gaia_dr4_excludes_binaries_from_train_and_flags_in_reserve(
    tmp_path, monkeypatch, dr4_config
):
    """DR4 selections exclude Gaia binaries from training stars while keeping
    and flagging them (GAIA_BINARY = 1) in the reserve catalogue."""
    from astropy.io import fits

    rng = np.random.default_rng(7)
    catalogue, _ = _catalogue(np.full(40, 0.75), rng)
    # Mark half the stars as Gaia binaries so binaries appear in BOTH splits
    bin_idx = np.arange(0, 40, 2)
    selected = _run(
        catalogue,
        tmp_path,
        monkeypatch,
        gaia_ra=catalogue["XWIN_WORLD"][bin_idx],
        gaia_dec=catalogue["YWIN_WORLD"][bin_idx],
        config=dr4_config,
    )
    # All 40 stars pass star_selection (binaries are not dropped at mask stage)
    assert selected.all()

    train_fits = tmp_path / "rand_split/star_split_ratio_90.fits"
    res_fits = tmp_path / "rand_split/star_split_ratio_10.fits"
    assert train_fits.is_file() and res_fits.is_file()

    with fits.open(train_fits) as h_tr, fits.open(res_fits) as h_res:
        d_tr = h_tr[1].data
        d_res = h_res[1].data
        assert "GAIA_BINARY" in d_tr.names and "GAIA_BINARY" in d_res.names
        # Zero binaries in training split
        assert np.all(d_tr["GAIA_BINARY"] == 0)
        # Reserve split retains all 4 (10% of 40) stars, including flagged binaries
        assert len(d_res) == 4
        assert np.any(d_res["GAIA_BINARY"] == 1)
        assert np.any(d_res["GAIA_BINARY"] == 0)
        # Training split holds only the non-vetoed stars of the 36-star training draw
        n_clean_total = 20
        n_clean_res = int(np.sum(d_res["GAIA_BINARY"] == 0))
        assert len(d_tr) == n_clean_total - n_clean_res
        assert d_tr["GAIA_BINARY"].dtype.kind == "i"
        assert d_res["GAIA_BINARY"].dtype.kind == "i"


def test_setools_train_veto_preserves_float32_vignet_dtype_and_units(tmp_path, monkeypatch):
    """Appending GAIA_BINARY in save_rand_split preserves float32 VIGNET format and units."""
    from astropy.io import fits

    rng = np.random.default_rng(11)
    cat, _ = _catalogue(np.full(20, 0.75), rng)
    cols = []
    for name in cat.dtype.names:
        arr = cat[name]
        if name == "VIGNET":
            cols.append(
                fits.Column(
                    name=name,
                    format=f"{arr.shape[1] * arr.shape[2]}E",
                    dim=f"({arr.shape[2]},{arr.shape[1]})",
                    array=arr.astype(np.float32),
                )
            )
        elif name == "MAG_AUTO":
            cols.append(fits.Column(name=name, format="1E", unit="mag", array=arr.astype(np.float32)))
        elif arr.dtype.kind == "i":
            cols.append(fits.Column(name=name, format="1J", array=arr))
        else:
            cols.append(fits.Column(name=name, format="1D", array=arr))
    fits_cat = fits.BinTableHDU.from_columns(cols).data
    _run(fits_cat, tmp_path, monkeypatch, gaia_ra=[cat["XWIN_WORLD"][0]], gaia_dec=[cat["YWIN_WORLD"][0]], config=HSM_GAIA_DR4)

    with fits.open(tmp_path / "rand_split/star_split_ratio_90.fits") as h:
        assert h[1].columns["VIGNET"].format.endswith("E")
        assert h[1].columns["MAG_AUTO"].format == "1E"
        assert h[1].columns["MAG_AUTO"].unit == "mag"
        assert h[1].columns["GAIA_BINARY"].format == "1I"


def test_only_certain_singles_are_fitted_and_every_other_star_is_kept(
    tmp_path, monkeypatch
):
    """star_selection_gaia_single: singles are fitted or held out (flag 0), and
    all others are in the validation file as binaries (1) or doubtful (2)."""
    from astropy.io import fits

    from shapepipe.pipeline import str_handler

    catalogue, _ = _catalogue(np.full(200, 0.75), np.random.default_rng(5))
    kind = np.arange(200) % 3
    monkeypatch.setattr(
        str_handler, "gaia_single", lambda ra, dec: (kind == 0).astype(np.int8)
    )
    binary = kind == 1
    selected = _run(
        catalogue,
        tmp_path,
        monkeypatch,
        gaia_ra=catalogue["XWIN_WORLD"][binary],
        gaia_dec=catalogue["YWIN_WORLD"][binary],
        config=GAIA_SINGLE,
    )
    assert selected.all()
    flag_at = dict(zip(catalogue["XWIN_WORLD"], kind))
    fitted, tested = (
        fits.getdata(tmp_path / f"rand_split/star_split_ratio_{r}.fits") for r in (90, 10)
    )
    assert len(fitted) + len(tested) == 200
    assert np.all(fitted["GAIA_BINARY"] == 0)
    assert 0 < np.sum(tested["GAIA_BINARY"] == 0) <= 20
    for part in (fitted, tested):
        np.testing.assert_array_equal(
            part["GAIA_BINARY"], [flag_at[x] for x in part["XWIN_WORLD"]]
        )


def test_the_fit_reads_no_flagged_star(tmp_path):
    """read_star_fits leaves out the stars flagged in GAIA_BINARY."""
    from astropy.io import fits

    from shapepipe.modules.jax_psf_package.data import read_star_fits

    n = 5
    flags = np.array([0, 1, 0, 2, 0], dtype=np.int16)
    header = fits.Header()
    header["GAIN"] = 1.6
    cards = np.array([[c.image for c in header.cards]])
    names = ("XWIN_IMAGE", "YWIN_IMAGE", "X_IMAGE", "Y_IMAGE", "SNR_WIN", "MAG_AUTO")
    columns = [fits.Column(c, "1D", array=np.arange(n) + 100.0) for c in names]
    columns += [
        fits.Column("VIGNET", "225E", dim="(15,15)", array=np.ones((n, 15, 15))),
        fits.Column("GAIA_BINARY", "1I", array=flags),
    ]
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column("Field Header Card", f"{cards.size * 80}A", dim=f"(80,{cards.size})", array=cards)],
        name="LDAC_IMHEAD",
    )
    path = tmp_path / "stars-0000000-0.fits"
    stars = fits.BinTableHDU.from_columns(columns, name="LDAC_OBJECTS")
    fits.HDUList([fits.PrimaryHDU(), imhead, stars]).writeto(path)
    np.testing.assert_array_equal(
        read_star_fits(path, compute_wcs_jac=False)["snr"], [100.0, 102.0, 104.0]
    )
