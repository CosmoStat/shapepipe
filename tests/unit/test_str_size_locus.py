"""``size_locus`` finds the size of the stars of a CCD.

The stars' windowed sizes follow a line against magnitude and compact galaxies
lie above it. The locus must stay on the stars where galaxies outnumber them and
where flagged objects are smaller.
"""

import numpy as np
import pytest

from shapepipe.pipeline import str_handler as sh
from shapepipe.pipeline.str_handler import size_locus

pytestmark = pytest.mark.decision("star_selection_psf.star_selection_box")

T_STAR = 4.6  # px^2, windowed size of a star at the pivot magnitude
SEEDS = range(10)


def on_locus(rng, mag, t_star):
    """Sizes of stars at ``mag``: the locus line, 3% wide."""
    line = t_star * (1 + sh.LOCUS_T_SLOPE * (mag - sh.LOCUS_T_MAG_PIVOT))
    return line * rng.normal(1, 0.03, mag.size)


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
    mag_star = rng.uniform(18.0, 20.5, 12)
    mag = np.concatenate([mag_star, rng.uniform(18.5, 20.5, 40)])
    size = np.concatenate(
        [on_locus(rng, mag_star, t_star), t_star * rng.normal(1.5, 0.08, 40)]
    )
    assert size_locus(size, mag) == pytest.approx(t_star, rel=0.04)

    monkeypatch.setattr(sh, "LOCUS_PEAK_FRACTION", 1.0)
    assert size_locus(size, mag) > 1.3 * t_star


@pytest.mark.parametrize("seed", SEEDS)
def test_vetoed_objects_do_not_place_the_locus(seed):
    """Cosmic rays smaller than the stars and three times as many are the lowest
    distinct peak, which the veto takes away."""
    rng = np.random.default_rng(seed)
    mag = rng.uniform(18.0, 20.5, 200)
    size = on_locus(rng, mag, T_STAR)
    size[50:] = T_STAR * rng.normal(0.6, 0.02, 150)
    veto = np.arange(200) >= 50
    assert size_locus(size, mag) < 0.7 * T_STAR
    assert size_locus(size, mag, veto) == pytest.approx(T_STAR, rel=0.03)


def test_undefined_without_bright_objects():
    assert np.isnan(size_locus(np.full(30, T_STAR), np.full(30, 23.0)))
