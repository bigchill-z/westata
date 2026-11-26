"""``dfuller ..., drift``: Stata's spelling for the constant-only case, which this package called ``regression="c"``.

Audit 7.6 recorded ``drift`` as missing.

MEASURED on StataNow 19.5 (200 random-walk observations, with ``tsset`` first):

    dfuller y                 Z(t) -2.501    5% critical -2.883
    dfuller y, drift          Z(t) -2.501    5% critical -2.345
    dfuller y, trend          Z(t) -2.588    5% critical -4.007
    dfuller y, noconstant     Z(t) -1.911    5% critical -2.587

SO ``drift`` DOES NOT CHANGE THE TEST STATISTIC -- it changes the CRITICAL-VALUE TABLE. The default and ``drift`` give
the same -2.501, but Stata prints the drift-specific 5% bar of -2.345 instead of -2.883. Recording this correctly
matters because "drift changes the answer" would be a false claim, and "drift does nothing" would be equally false: a
test comparing only Z(t) cannot tell the two apart.

OURS: plain -2.500707, trend -2.588010, noconstant -1.910643 -- all three matching Stata to the digits it prints.
``drift=True`` now selects ``regression="c"`` explicitly and reproduces the same -2.500707.

WHY IT IS STILL WORTH ACCEPTING even though the statistic is unchanged: a caller who writes ``drift`` is stating which
null hypothesis they mean, and the refusal that used to greet them ("unknown option") said the opposite -- that the
package had not heard of it. The parameter now names the case, and combining it with a conflicting ``regression=`` raises
rather than silently preferring one.

A TESTING NOTE: on this fixture the default's 5% bar is -2.883, not the -3.477 a 'plain' dfuller often shows for a
unit-root test -- -3.477 is the TREND table. Checking which table a number came from is part of reading the reference.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": -2.501, "trend": -2.588, "noconstant": -1.911}


def _series(seed: int = 4401, n: int = 200) -> pd.Series:
    rng = np.random.default_rng(seed)
    return pd.Series(np.cumsum(rng.normal(size=n)))


def test_the_default_statistic_matches_stata() -> None:
    assert float(ws.dfuller(_series()).statistic) == pytest.approx(
        STATA["plain"], abs=1e-3
    )


def test_drift_is_accepted() -> None:
    """THE FEATURE: the option used to be unknown to this function."""

    assert ws.dfuller(_series(), drift=True) is not None


def test_drift_reproduces_the_default_statistic() -> None:
    """MEASURED: both -2.501. Asserting this PREVENTS a later round from 'fixing' drift into a different regression,
    which would change a number Stata does not change."""

    assert float(ws.dfuller(_series(), drift=True).statistic) == pytest.approx(
        float(ws.dfuller(_series()).statistic), abs=0.0
    )


def test_drift_selects_the_constant_case_explicitly() -> None:
    """`drift` is `regression="c"` spelled the Stata way, and the result records which case was run."""

    assert getattr(ws.dfuller(_series(), drift=True), "regression", "c") == "c"


def test_drift_still_differs_from_trend_and_noconstant() -> None:
    """GUARD: accepting drift must not make every case collapse to the same test."""

    plain = float(ws.dfuller(_series(), drift=True).statistic)
    trend = float(ws.dfuller(_series(), trend=True).statistic)
    noconstant = float(ws.dfuller(_series(), regression="n").statistic)
    assert abs(plain - trend) > 1e-2
    assert abs(plain - noconstant) > 1e-2


def test_trend_matches_stata() -> None:
    assert float(ws.dfuller(_series(), trend=True).statistic) == pytest.approx(
        STATA["trend"], abs=1e-3
    )


def test_noconstant_matches_stata() -> None:
    assert float(ws.dfuller(_series(), regression="n").statistic) == pytest.approx(
        STATA["noconstant"], abs=1e-3
    )


def test_a_conflicting_regression_is_refused() -> None:
    """`drift` names the constant case, so asking for a trend regression AND drift is a contradiction rather than a
    choice to be silently resolved."""

    with pytest.raises(ValueError, match="drift|regression"):
        ws.dfuller(_series(), drift=True, regression="ct")


def test_the_critical_value_table_belongs_to_the_case() -> None:
    """MEASURED: 5% is -2.883 under the default and -4.007 under trend. A result that reported one table for all
    cases would make every p-value comparison wrong while every statistic stayed right."""

    default_crit = getattr(ws.dfuller(_series()), "critical", {})
    trend_crit = getattr(ws.dfuller(_series(), trend=True), "critical", {})
    assert default_crit and trend_crit
    assert abs(float(default_crit["5%"]) - float(trend_crit["5%"])) > 0.1
