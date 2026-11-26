"""``dfgls ..., ers``: a FIXED critical-value table that ignores the lag order.

Audit 7.7 recorded ``ers`` as missing. It is the second option this span whose whole effect is on the critical values
rather than the statistic (the first was ``dfuller, drift`` in round 140), and measuring it first is what made that
distinction visible.

MEASURED on StataNow 19.5 (200 random-walk observations):

    dfgls y            lag 14  tau -2.587   5% -2.799   10% -2.521
                       lag 13  tau -2.796   5% -2.812   10% -2.533
    dfgls y, ers       lag 14  tau -2.587   5% -2.930   10% -2.640
                       lag 13  tau -2.796   5% -2.930   10% -2.640

TWO DIFFERENCES, both worth stating:

1. THE STATISTIC IS UNCHANGED. tau is -2.587 either way. Only the bar it is judged against moves.
2. THE TABLE STOPS DEPENDING ON THE LAG. Without ``ers`` the 5% column drifts from -2.799 at lag 14 to -2.812 at lag
   13, because ``GetCritT`` is a response surface in ``lags/nobs``. With ``ers`` it is -2.930 at BOTH, i.e. a single
   fixed row.

So a test comparing only tau would call the option a no-op, and a test checking only "5% changed" would miss that the
POINT is the loss of lag dependence. The assertions here cover both, plus that the 5% column is constant across lags
when the option is on.

OURS: lag 14 tau -2.587 with 5% -2.799 plain and -2.930 with ``ers`` -- matching Stata to its printed digits, and the
statistic bit-identical between the two calls.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "tau_lag14": -2.587,
    "plain_5_lag14": -2.799,
    "plain_5_lag13": -2.812,
    "ers_5": -2.930,
    "ers_10": -2.640,
}


def _series(seed: int = 4401, n: int = 200) -> pd.Series:
    rng = np.random.default_rng(seed)
    return pd.Series(np.cumsum(rng.normal(size=n)))


def _cell(fitted, lag: int):
    for cell in fitted.cells:
        if int(cell.lags) == lag:
            return cell
    raise AssertionError(f"lag {lag} not in the table")


def test_the_default_statistic_matches_stata() -> None:
    assert float(_cell(ws.df_gls(_series()), 14).statistic) == pytest.approx(
        STATA["tau_lag14"], abs=1e-3
    )


def test_ers_is_accepted() -> None:
    """THE FEATURE: it used to raise `unexpected keyword argument 'ers'`."""

    assert ws.df_gls(_series(), ers=True) is not None


def test_ers_leaves_the_statistic_alone() -> None:
    """MEASURED: tau is -2.587 either way. Asserting this PREVENTS a later round from "fixing" ers into a different
    test, which would change a number Stata does not change."""

    plain = float(_cell(ws.df_gls(_series()), 14).statistic)
    with_ers = float(_cell(ws.df_gls(_series(), ers=True), 14).statistic)
    assert with_ers == pytest.approx(plain, abs=0.0)


def test_ers_changes_the_five_percent_bar() -> None:
    assert float(_cell(ws.df_gls(_series(), ers=True), 14).critical_5) == pytest.approx(
        STATA["ers_5"], abs=1e-6
    )


def test_ers_changes_the_ten_percent_bar_too() -> None:
    """Pinning both columns stops an implementation that swapped only one."""

    assert float(
        _cell(ws.df_gls(_series(), ers=True), 14).critical_10
    ) == pytest.approx(STATA["ers_10"], abs=1e-6)


def test_the_default_table_depends_on_the_lag_order() -> None:
    """THE PROPERTY ers REMOVES. Without it the 5% column drifts with the lag, which is why the two commands
    are not interchangeable in their p-value comparison.

    Tolerance is 1e-3 because Stata PRINTS three decimals (-2.799) while the response surface evaluates to
    -2.798729 -- the difference is rounding on display, not a numerical disagreement.
    """

    fitted = ws.df_gls(_series())
    assert float(_cell(fitted, 14).critical_5) == pytest.approx(
        STATA["plain_5_lag14"], abs=1e-3
    )
    assert float(_cell(fitted, 13).critical_5) == pytest.approx(
        STATA["plain_5_lag13"], abs=1e-3
    )
    assert abs(
        float(_cell(fitted, 14).critical_5) - float(_cell(fitted, 13).critical_5)
    ) > 1e-4


def test_the_ers_table_does_NOT_depend_on_the_lag_order() -> None:
    """THE POINT OF THE OPTION, and the assertion a "5% changed" check would miss entirely."""

    fitted = ws.df_gls(_series(), ers=True)
    five_14 = float(_cell(fitted, 14).critical_5)
    five_13 = float(_cell(fitted, 13).critical_5)
    assert five_14 == pytest.approx(five_13, abs=0.0)


def test_the_result_remembers_which_table_was_used() -> None:
    assert getattr(ws.df_gls(_series(), ers=True), "ers", False) is True
    assert getattr(ws.df_gls(_series()), "ers", True) is False


def test_an_unknown_option_is_still_refused() -> None:
    """`ers` was one of the options this function rejected; widening the signature for it must not turn every
    spelling into a silent acceptance."""

    with pytest.raises(TypeError, match="unexpected keyword"):
        ws.df_gls(_series(), nonsense=True)
