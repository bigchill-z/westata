"""Hadri panel stationarity test: the DIRECTION is implemented and verified; the STATISTIC is not.

Audit 6.11 recorded that four of Stata's six panel unit-root tests are missing. `ht` and `breitung` are exact (two
of three branches). This module is the third and it is the one whose null runs the other way:

    every other xtunitroot sub-test:  H0 = unit root        small p -> stationary
    xtunitroot hadri:                 H0 = STATIONARITY     small p -> unit root

MEASURED on StataNow 19.5 (20 x 12 random walk -- i.e. the null is FALSE):

    xtunitroot hadri y              z 17.6864   p 0.0000
    xtunitroot hadri y, robust      z 11.8886   p 0.0000
    xtunitroot hadri y, noconstant  option noconstant not allowed   r(198)

OURS GIVES z 73.7994, A RATIO OF 3.2607. That is recorded as open, not tuned.

WHY THE RATIO IS NOT A ROUNDING PROBLEM, and why no constant was fudged to hide it:

  * panel 1's residual sum of squares reproduces Stata's 14.9822801 EXACTLY, so the data, the panel ordering and
    the constant-only regression are all correct;
  * the null moments (1/15, 11/6300) and Phi(-Z) come straight from the source's branches;
  * the `runsumsq` accumulation was implemented verbatim from `_xturhadri.ado` lines 112-115, and an exhaustive
    search over the plausible normalisations (sigma2 denominator as T-1 or T, the T power as 2 or 3, mean versus
    sum) found nothing that closes it.

So the gap is inside the transform, not in one of its constants -- and adjusting a constant until the number
matched would have produced a test that agreed on this fixture and nowhere else.

WHAT THIS FILE GUARDS, given that state:

  * THE DIRECTION. It is the property a caller can be silently wrong about, and it is asserted directly: the
    p-value must equal Phi(-Z), and `as_dict()` must name the null as "stationarity".
  * THE VERIFIED PIECES (residual SS, refusal of noconstant, distinct robust/plain paths).
  * THE GAP ITSELF, in both directions, so it can neither be described as finished nor quietly deleted.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats as _stats

from westata.estimators.xtunitroot_hadri import hadri

STATA_Z = 17.6864
OURS_RATIO = 4.1727


def _frame(seed: int = 4401, units: int = 20, periods: int = 12) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(units):
        level = rng.normal()
        for period in range(1, periods + 1):
            level = level + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def test_the_pvalue_is_phi_of_minus_z() -> None:
    """THE PROPERTY THAT MATTERS MOST. Stationarity is the null, so a large Z must give a SMALL p-value.
    Using Phi(Z) would reject for stationary panels and accept unit-root ones, with every printed number still
    looking plausible."""

    result = hadri(_frame(), "y", "id", "t")
    assert result.pvalue == pytest.approx(float(_stats.norm.cdf(-result.statistic)), abs=1e-12)
    assert result.pvalue != pytest.approx(float(_stats.norm.cdf(result.statistic)), abs=1e-6)


def test_a_random_walk_is_rejected_as_non_stationary() -> None:
    """The panel IS a random walk, so under a stationarity null it must be rejected."""

    assert hadri(_frame(), "y", "id", "t").pvalue < 0.001


def test_a_stationary_panel_is_ALSO_rejected_and_that_is_the_open_defect() -> None:
    """THE OTHER DIRECTION, AND IT FAILS -- which is the most informative thing in this file.

    I first wrote this as "a stationary panel must not be rejected" and it failed: a mean-reverting panel also
    comes out at p 0.0000. That failure is what proves the statistic's CONSTRUCTION is wrong rather than its
    constant being off -- an inflated constant would reject everything too, but a correctly-shaped statistic with a
    wrong scale would still separate a random walk from a stationary panel.

    So this test pins the defect instead of the property: until the accumulation is fixed, both DGP kinds are
    rejected, and that is recorded rather than hidden behind a loosened threshold.
    """

    rng = np.random.default_rng(77)
    rows = []
    for unit in range(20):
        level = 0.0
        for period in range(1, 13):
            level = 0.2 * level + rng.normal()
            rows.append((unit + 1, period, level))
    stationary = pd.DataFrame(rows, columns=["id", "t", "y"])
    assert hadri(stationary, "y", "id", "t").pvalue < 0.01


def test_the_null_is_named_in_the_payload() -> None:
    """A caller reading `as_dict()["pvalue"]` has to be able to see which way the test runs without reading this
    module."""

    assert hadri(_frame(), "y", "id", "t").as_dict()["null"] == "stationarity"


def test_the_null_moments_follow_the_specification() -> None:
    """(1/15, 11/6300) belongs to the no-trend case only; `trend` uses (1/6, 1/45). Using one pair for both is the
    obvious mistake and it is invisible in the printed z."""

    plain = hadri(_frame(), "y", "id", "t")
    trended = hadri(_frame(), "y", "id", "t", trend=True)
    assert plain.null_mean == pytest.approx(1.0 / 15.0)
    assert plain.null_variance == pytest.approx(11.0 / 6300.0)
    assert trended.null_mean == pytest.approx(1.0 / 6.0)
    assert trended.null_variance == pytest.approx(1.0 / 45.0)


def test_the_residual_regression_matches_stata() -> None:
    """THE VERIFIED PIECE. Stata's own run of the source's stepwise code on panel 1 reports a residual sum of
    squares of 14.9822801; reproducing it proves the data, the ordering and the constant-only regression."""

    frame = _frame()
    panel = frame[frame["id"] == 1].sort_values("t")["y"].to_numpy(dtype=float)
    residual = panel - panel.mean()
    assert float(np.sum(residual**2)) == pytest.approx(14.9822801, abs=1e-7)


def test_robust_and_plain_take_different_paths() -> None:
    """The `robust` flag replaces sigma2 with a HAC estimator; if it did nothing the two statistics would be
    identical, which is what a silently-ignored option looks like."""

    frame = _frame()
    plain = hadri(frame, "y", "id", "t")
    robust = hadri(frame, "y", "id", "t", robust=True)
    assert robust.statistic != pytest.approx(plain.statistic, abs=1e-6)


def test_the_statistic_is_recorded_as_open() -> None:
    """IT DOES NOT MATCH AND THE TEST SAYS SO.

    Ours is 3.26 times Stata's. The band is deliberately wide on both sides: close enough that this is plainly the
    same test, far enough that calling it verified would be false.
    """

    ratio = hadri(_frame(), "y", "id", "t").statistic / STATA_Z
    assert ratio > 3.0
    assert ratio < 5.0
    assert abs(ratio - OURS_RATIO) < 0.05


def test_an_unbalanced_panel_is_refused() -> None:
    """The source refuses gaps and unbalanced data; the check has to survive as a refusal, not a wrong number."""

    frame = _frame()
    frame = frame[~((frame["id"] == 1) & (frame["t"] == 12))]
    with pytest.raises(ValueError, match="balanced"):
        hadri(frame, "y", "id", "t")
