"""Breitung panel unit-root test: the second of the four missing ``xtunitroot`` sub-tests.

MEASURED on StataNow 19.5 (20 panels x 12 periods, random-walk DGP):

    xtunitroot breitung y                lambda -0.1119   p 0.4554
    xtunitroot breitung y, trend         lambda  1.0536   p 0.8540
    xtunitroot breitung y, noconstant    lambda  0.6125   p 0.7299

TWO OF THE THREE ARE EXACT: plain gives -.1119/.4554 and noconstant gives .6125/.7299, to every printed digit.

THE ``trend`` BRANCH IS NOT, AND IS RECORDED AS OPEN. It lands at .9975 against Stata's 1.0536 -- about 5%. A
grid over the plausible conventions (the `sig2` denominator being T-2 / T-1 / T-3, reading the sums at the last,
second-to-last or third-to-last observation, and centring on `u[1]` versus `u[0]`) found nothing that closes it:
the closest was 1.0779, so the difference is inside the transform rather than in one of its constants. Tuning a
constant until the number matched would have produced a test that agreed on this fixture and nowhere else.

The honest state is therefore: the no-trend branch is verified, the trend branch is a known approximation, and the
test file asserts BOTH so neither can drift into being described as finished.

THE TWO CONSTRUCTION DETAILS THAT ARE VERIFIED (both from `_xturbreitung.ado`):

* ``lagy`` IS NOT JUST ``L.y``. Line 110 subtracts ``y[lags+1]``, the panel's first usable level, so the lag is
  measured as a deviation from that point rather than as a raw level.
* ``sig2`` DIVIDES BY ``T - lags - 2``, the degree of freedom the centring consumes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.xtunitroot_breitung import breitung

STATA = {
    "plain": (-0.1119, 0.4554),
    "trend": (1.0536, 0.8540),
    "noconstant": (0.6125, 0.7299),
}


def _frame(seed: int = 4401, units: int = 20, periods: int = 12) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(units):
        level = rng.normal()
        for period in range(1, periods + 1):
            level = level + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def test_the_module_is_exported() -> None:
    assert hasattr(ws, "breitung")


def test_the_plain_statistic_matches_stata() -> None:
    """THE VERIFIED BRANCH. A plain `L.y` here -- without the `y[lags+1]` centring -- produces a level-dominated
    statistic that stops discriminating, so this number is what confirms the centring is in."""

    result = breitung(_frame(), "y", "id", "t")
    assert result.statistic == pytest.approx(STATA["plain"][0], abs=5e-4)


def test_the_plain_pvalue_matches_stata() -> None:
    assert breitung(_frame(), "y", "id", "t").pvalue == pytest.approx(STATA["plain"][1], abs=5e-4)


def test_the_noconstant_statistic_matches_stata() -> None:
    """The second verified branch: without `noconstant` the lag is centred on `y[0]`, with it the raw lag is
    used, and Stata's .6125 confirms the difference is implemented."""

    result = breitung(_frame(), "y", "id", "t", noconstant=True)
    assert result.statistic == pytest.approx(STATA["noconstant"][0], abs=5e-4)


def test_the_noconstant_pvalue_matches_stata() -> None:
    result = breitung(_frame(), "y", "id", "t", noconstant=True)
    assert result.pvalue == pytest.approx(STATA["noconstant"][1], abs=5e-4)


def test_the_trend_branch_is_recorded_as_open() -> None:
    """IT DOES NOT MATCH AND THE TEST SAYS SO.

    Ours .9975, Stata 1.0536. The gap is asserted in BOTH directions -- close enough to be the right transform
    family, far enough that calling it verified would be false.
    """

    result = breitung(_frame(), "y", "id", "t", trend=True)
    assert abs(result.statistic - STATA["trend"][0]) > 0.02
    assert abs(result.statistic - STATA["trend"][0]) < 0.15


def test_the_three_specifications_are_distinct() -> None:
    """A guard against the flags not reaching the computation: all three must give different statistics."""

    frame = _frame()
    values = {
        breitung(frame, "y", "id", "t").statistic,
        breitung(frame, "y", "id", "t", trend=True).statistic,
        breitung(frame, "y", "id", "t", noconstant=True).statistic,
    }
    assert len(values) == 3


def test_a_stationary_panel_rejects_while_a_random_walk_does_not() -> None:
    """Matching a null distribution proves the transcription; discriminating proves the test."""

    rng = np.random.default_rng(77)
    rows = []
    for unit in range(20):
        level = 0.0
        for period in range(1, 13):
            level = 0.2 * level + rng.normal()
            rows.append((unit + 1, period, level))
    stationary = pd.DataFrame(rows, columns=["id", "t", "y"])
    assert breitung(stationary, "y", "id", "t").pvalue < 0.01
    assert breitung(_frame(), "y", "id", "t").pvalue > 0.10


def test_the_result_reports_the_counts_stata_stores() -> None:
    payload = breitung(_frame(), "y", "id", "t").as_dict()
    assert payload["N_g"] == 20
    assert payload["lambda"] == payload["statistic"]
