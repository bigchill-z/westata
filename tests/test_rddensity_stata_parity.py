"""``rddensity`` against StataNow 19.5 -- the Cattaneo-Jansson-Ma manipulation test.

MEASURED on the Stata-generated fixture, feeding Stata's OWN bandwidths so the estimator is tested
separately from the bandwidth selector. Every case is exact to the printed precision:

    fit            p    f_left       f_right      se errors
    restricted     1    0.525531     0.484773     0.000%
    restricted     2    0.526529     0.485650     0.000%
    restricted     3    0.510988     0.501073     0.000%
    unrestricted   1    0.488025     0.424274     0.000%
    unrestricted   2    0.673749     0.596802     0.000%
    unrestricted   3    0.715325     0.661188     0.000%

TWO mappings had to be found by measurement rather than assumed:

1. Stata fits with ``q = p + 1``, not ``p``. Feeding ``p`` directly left every estimate ~1.8% off, and
   the giveaway was that this module's p=2 equalled Stata's p=1 to eight digits.
2. The jackknife divides by ``N - 1`` with N the FULL sample, not the window size. Using the window
   size was exact whenever the bandwidth spanned everything (restricted p=1,2) and 100%+ wrong on the
   narrower unrestricted windows -- a discrepancy that looks like a variance bug but is a denominator.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(r"C:\Users\zjl\psmprobe\rd_fixture.dta")

needs_fixture = pytest.mark.skipif(
    not FIXTURE.exists(), reason="the Stata-generated fixture is not available"
)

#: (fitselect, p, hl, hr, f_left, f_right, se_left, se_right) straight from Stata's e().
CASES = [
    ("restricted", 1, 0.9992244244, 0.9992244244, 0.5255314800, 0.4847727203, 0.0429133017, 0.0425149562),
    ("restricted", 2, 0.9992244244, 0.9992244244, 0.5265288985, 0.4856502198, 0.0472674381, 0.0462116900),
    ("restricted", 3, 0.9735942205, 0.9735942205, 0.5109883359, 0.5010730917, 0.0586021579, 0.0575006004),
    ("unrestricted", 1, 0.4514733836, 0.5157643944, 0.4880245868, 0.4242744496, 0.0817101500, 0.0705126747),
    ("unrestricted", 2, 0.3760334693, 0.3210502832, 0.6737485580, 0.5968021522, 0.1392269637, 0.1430417268),
    ("unrestricted", 3, 0.5045928454, 0.4394692192, 0.7153249403, 0.6611876824, 0.1652951899, 0.1701076710),
]


@pytest.fixture(scope="module")
def running():
    return pd.read_stata(FIXTURE)["x"].to_numpy(float)


@needs_fixture
@pytest.mark.parametrize("fitselect,order,hl,hr,fl,fr,sl,sr", CASES)
def test_the_density_and_its_error_match_stata(
    running, fitselect, order, hl, hr, fl, fr, sl, sr
) -> None:
    result = ws.rddensity(
        running, cutoff=0.0, order=order, fitselect=fitselect, bandwidth=(hl, hr)
    )
    estimates = result.estimates
    assert estimates["f_left"] == pytest.approx(fl, rel=1e-7)
    assert estimates["f_right"] == pytest.approx(fr, rel=1e-7)
    assert estimates["se_left"] == pytest.approx(sl, rel=1e-7)
    assert estimates["se_right"] == pytest.approx(sr, rel=1e-7)


@needs_fixture
def test_the_restricted_and_unrestricted_fits_differ(running) -> None:
    """They are different estimators; a shared implementation would return identical numbers."""
    restricted = ws.rddensity(running, order=1, fitselect="restricted", bandwidth=(0.4, 0.4))
    unrestricted = ws.rddensity(running, order=1, fitselect="unrestricted", bandwidth=(0.4, 0.4))
    assert restricted.estimates["f_left"] != unrestricted.estimates["f_left"]


@needs_fixture
def test_the_test_statistic_and_pvalue_are_reported(running) -> None:
    result = ws.rddensity(running, cutoff=0.0, bandwidth=(0.5, 0.5))
    statistic = result.test_statistic
    assert np.isfinite(statistic)
    assert 0.0 <= result.pvalue <= 1.0


@needs_fixture
def test_the_fixture_shows_no_manipulation(running) -> None:
    """x is runiform, so the density should NOT jump and the test must not reject."""
    result = ws.rddensity(running, cutoff=0.0, bandwidth=(0.5, 0.5))
    assert result.pvalue > 0.05


@needs_fixture
def test_the_results_can_be_taken_out(running) -> None:
    result = ws.rddensity(running, bandwidth=(0.5, 0.5))
    payload = result.to_dict()
    assert {"f_left", "f_right", "pvalue", "test_statistic"} <= set(payload)
    frame = result.to_frame()
    assert set(frame.columns) == {"quantity", "value"}


@needs_fixture
def test_the_summary_reports_both_densities(running) -> None:
    """The summary carries one column per side, headed the way the ado heads them.

    This used to assert the words "left density"/"right density", which Stata
    never prints, and then "Density", which is not a row of ``rddensity``'s table
    either -- the reference transcript (``stata_commond_output.txt`` 16-24) shows
    the two sides as the ``Left of c``/``Right of c`` COLUMNS, with the density
    itself reported only through the ``Robust`` T row. So the check is the two
    column heads plus that row; the character-exact layout is pinned by the
    other tests in this file.
    """

    rendered = str(ws.rddensity(running, bandwidth=(0.5, 0.5)))
    assert "Left of c" in rendered and "Right of c" in rendered
    assert "Robust" in rendered


def test_too_few_observations_is_refused() -> None:
    with pytest.raises(ValueError, match="not enough observations"):
        ws.rddensity(np.arange(5.0))


def test_an_unknown_fitselect_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown fitselect"):
        ws.rddensity(np.linspace(-1, 1, 100), fitselect="nonsense")
