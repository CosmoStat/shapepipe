"""``locus_nsigma`` measures distance from the stellar locus in windowed size.

Stars scatter about a line in windowed size against magnitude, by an
intrinsic width plus measurement noise that grows as they get fainter;
galaxies lie above it. The distance must keep stars at every magnitude and
drop galaxies, and the locus must stay on the stars where compact galaxies
outnumber them.
"""

from pathlib import Path

import numpy as np
import pytest

from shapepipe.pipeline import str_handler as sh
from shapepipe.pipeline.str_handler import (
    StrInterpreter,
    locus_nsigma,
    size_locus,
)

pytestmark = pytest.mark.decision("star_selection_psf.star_selection_box")

SETOOLS = (
    Path(__file__).resolve().parents[2]
    / "workflow/config/cfis/star_selection.setools"
)
T_STAR = 4.6  # px^2, windowed size of a star at the pivot magnitude
SEEDS = range(10)


def catalogue(mag, size):
    """A SExtractor-like catalogue with the columns the selection reads."""
    snr = 10 ** (-0.4 * (mag - 24.5))
    cat = np.zeros(
        mag.size,
        dtype=[
            ("X2WIN_IMAGE", "f8"),
            ("Y2WIN_IMAGE", "f8"),
            ("MAG_AUTO", "f8"),
            ("SNR_WIN", "f8"),
            ("FLAGS", "i4"),
            ("IMAFLAGS_ISO", "i4"),
            ("MASK_EXT", "i4"),
        ],
    )
    cat["X2WIN_IMAGE"] = cat["Y2WIN_IMAGE"] = size / 2
    cat["MAG_AUTO"], cat["SNR_WIN"] = mag, snr
    return cat


def on_locus(rng, mag, t_star):
    """Sizes of stars at ``mag``: the locus line with its width and noise."""
    snr = 10 ** (-0.4 * (mag - 24.5))
    line = t_star * (1 + sh.LOCUS_T_SLOPE * (mag - sh.LOCUS_T_MAG_PIVOT))
    noise = np.sqrt(sh.LOCUS_T_WIDTH**2 + (sh.LOCUS_T_NOISE / snr) ** 2)
    return line * (1 + noise * rng.standard_normal(mag.size))


def ccd(seed, n_star=150, n_gal=600):
    """Stars on the locus and galaxies above it, as one CCD's catalogue."""
    rng = np.random.default_rng(seed)
    mag = np.concatenate(
        [rng.uniform(17.0, 22.5, n_star), rng.uniform(19.0, 24.0, n_gal)]
    )
    size = on_locus(rng, mag, T_STAR)
    size[n_star:] *= 1.5 + rng.exponential(0.6, n_gal)
    return catalogue(mag, size), np.arange(mag.size) < n_star


def star_selection(setools=None):
    """The [MASK:star_selection] lines of the config, as SETools reads them."""
    setools = setools or SETOOLS
    section = setools.read_text().split("[MASK:star_selection]")[1]
    section = section.split("\n[")[0]
    return [
        line.strip()
        for line in section.splitlines()
        if line.strip()
        and not line.startswith("#")
        and not line.startswith(("FLAGS", "IMAFLAGS_ISO", "MASK_EXT"))
    ]


def select(cat):
    keep = np.ones(len(cat), dtype=bool)
    for line in star_selection():
        keep &= StrInterpreter(
            line.replace(" ", ""), cat, make_compare=True, mask_dict={}
        ).result
    return keep


@pytest.mark.parametrize("seed", SEEDS)
def test_keeps_stars_at_every_magnitude(seed):
    cat, star = ccd(seed)
    keep = select(cat)
    for lo, hi in [(18, 20), (20, 21.5), (21.5, 22.5)]:
        m = star & (cat["MAG_AUTO"] >= lo) & (cat["MAG_AUTO"] < hi)
        assert keep[m].mean() > 0.95


@pytest.mark.parametrize("seed", SEEDS)
def test_drops_bright_galaxies(seed):
    cat, star = ccd(seed)
    keep = select(cat)
    m = ~star & (cat["MAG_AUTO"] > 18) & (cat["MAG_AUTO"] < 20.5)
    assert keep[m].mean() < 0.02


@pytest.mark.parametrize("seed", SEEDS)
def test_compact_galaxies_outnumbering_the_stars_do_not_take_the_locus(
    seed, monkeypatch
):
    """Sharp seeing on a star-poor CCD (exposure 3141447p, 0.42 arcsec).

    12 stars at 18-20.5 sit below 40 compact galaxies at 1.5 times their
    size, whose peak is the taller. The locus is the lowest distinct peak,
    so it stays on the stars; the highest peak would centre on galaxies.
    """
    t_star = 1.75  # px^2, a 2.2 px FWHM
    rng = np.random.default_rng(seed)
    mag_star = np.concatenate(
        [rng.uniform(18.0, 20.5, 12), rng.uniform(20.5, 22.5, 20)]
    )
    mag_gal = rng.uniform(18.5, 20.5, 40)
    mag = np.concatenate([mag_star, mag_gal])
    size = np.concatenate(
        [
            on_locus(rng, mag_star, t_star),
            t_star * rng.normal(1.5, 0.08, mag_gal.size),
        ]
    )
    cat = catalogue(mag, size)
    star = np.arange(mag.size) < mag_star.size

    assert size_locus(size, mag) == pytest.approx(t_star, rel=0.03)
    keep = select(cat)
    assert keep[star].mean() > 0.9
    assert keep[~star].mean() < 0.05

    monkeypatch.setattr(sh, "LOCUS_PEAK_FRACTION", 1.0)
    assert size_locus(size, mag) > 1.3 * t_star


@pytest.mark.parametrize("seed", SEEDS)
def test_flagged_objects_do_not_place_the_locus(seed):
    """Cosmic rays the mask flags, smaller than the stars and three times as
    many at 18-20.5, are the lowest distinct peak: without the veto they take
    the locus and most stars fall outside it."""
    rng = np.random.default_rng(seed)
    cat, star = ccd(seed)
    n_cr = 3 * int((star & (cat["MAG_AUTO"] < 20.5)).sum())
    cr = catalogue(
        rng.uniform(18.0, 20.5, n_cr), T_STAR * rng.normal(0.6, 0.02, n_cr)
    )
    cr["IMAFLAGS_ISO"] = 8
    cat = np.concatenate([cat, cr])
    star = np.concatenate([star, np.zeros(n_cr, dtype=bool)])
    size = cat["X2WIN_IMAGE"] + cat["Y2WIN_IMAGE"]
    veto = cat["FLAGS"] + cat["IMAFLAGS_ISO"]

    assert size_locus(size, cat["MAG_AUTO"]) < 0.7 * T_STAR
    assert size_locus(size, cat["MAG_AUTO"], veto) == pytest.approx(
        T_STAR, rel=0.03
    )
    star &= cat["MAG_AUTO"] > 18
    keep = select(cat)
    assert keep[star].mean() > 0.95
    assert not keep[cat["IMAFLAGS_ISO"] > 0].any()
    unvetoed = locus_nsigma(size, cat["MAG_AUTO"], cat["SNR_WIN"]) < 4
    assert unvetoed[star].mean() < 0.5
    # A veto summed over three columns, as with a sky-mask column added.
    def line(veto):
        return StrInterpreter(
            f"locus_nsigma(X2WIN_IMAGE+Y2WIN_IMAGE,MAG_AUTO,SNR_WIN,{veto})<4",
            cat,
            make_compare=True,
            mask_dict={},
        ).result

    np.testing.assert_array_equal(
        line("FLAGS+IMAFLAGS_ISO+FLAGS"), line("FLAGS+IMAFLAGS_ISO")
    )


def test_undefined_without_objects_in_the_centre_range():
    cat, _ = ccd(0)
    cat["MAG_AUTO"] = 23.0
    d = locus_nsigma(
        cat["X2WIN_IMAGE"] + cat["Y2WIN_IMAGE"], cat["MAG_AUTO"], cat["SNR_WIN"]
    )
    assert np.all(np.isinf(d))
    assert not select(cat).any()


def test_config_selects_four_sigma_to_22p5():
    assert star_selection() == [
        "MAG_AUTO > 18.",
        "MAG_AUTO < 22.5",
        "locus_nsigma(X2WIN_IMAGE+Y2WIN_IMAGE,MAG_AUTO,SNR_WIN,FLAGS+IMAFLAGS_ISO+MASK_EXT) < 4",
    ]


def test_hsm_gaia_config_selects_hsm_t_rel_and_gaia_binary_to_22p5():
    assert star_selection(
        SETOOLS.with_name("star_selection_hsm_gaia.setools")
    ) == [
        "MAG_AUTO > 18.",
        "MAG_AUTO < 22.5",
        "hsm_t_rel(VIGNET,MAG_AUTO,FLAGS+IMAFLAGS_ISO+MASK_EXT) < 0.12",
        "gaia_binary(XWIN_WORLD,YWIN_WORLD) == 0",
    ]
