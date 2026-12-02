"""`dfuller y, lags(#) trend reg` -- reproducing Stata's regression table.

Two defects were measured on nelson_plosser.dta, `dfuller lrgnp, lags(9) trend reg`
(StataNow 19.5):

1. THE DESIGN MATRIX COLUMNS HAD DIFFERENT LENGTHS, so `regress=True` raised
   "all the input array dimensions except for the concatenation axis must match". The cause was
   `lrgnp` opening with 49 missing values: the code differenced the raw column, and the lag
   slices `series[lag-1:-1]` do not shrink with the lag, so with lags(9) the level column had 61
   rows and the lag columns 60. Stata uses 62 usable observations, lag(9) leaves N = 52.

2. THE LABELS WERE WRONG: rows read `L2.`..`L10.` instead of Stata's `LD.`..`L9D.`, the header
   said `D.y` rather than `D.lrgnp`, and `_cons` came before `_trend` where Stata puts `_trend`
   first.

Stata reference, verbatim:

    Number of obs  = 52      Number of lags = 9
    Z(t) = -2.308   crit 1% -4.146  5% -3.498  10% -3.179
    MacKinnon p = 0.4296

    D.lrgnp | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
    lrgnp   L1. |  -.2431874   .1053744    -2.31   0.026     -.456157   -.0302179
            LD. |   .4268154   .1533028     2.78   0.008     .1169789     .736652
            ...
           L9D. |  -.1339387   .1441335    -0.93   0.358     -.4252433     .157366
         _trend |   .0083664    .003355     2.49   0.017     .0015856    .0151471
          _cons |   1.091761   .4663261     2.34   0.024     .1492807    2.034241
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nelson_plosser.dta"
pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nelson_plosser.dta is not available"
)


@pytest.fixture(scope="module")
def lrgnp():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return frame["lrgnp"]


def test_regress_runs_with_lags_and_trend(lrgnp) -> None:
    """It used to raise a dimension mismatch on a series with leading missing values."""

    result = ws.dfuller(lrgnp, lags=9, trend=True, regress=True)
    assert result.observations == 52
    assert result.lags == 9


def test_the_test_statistic_matches_stata(lrgnp) -> None:
    result = ws.dfuller(lrgnp, lags=9, trend=True, regress=True)
    assert round(float(result.statistic), 3) == -2.308
    assert round(float(result.pvalue), 4) == 0.4296


def test_the_critical_values_match_stata(lrgnp) -> None:
    result = ws.dfuller(lrgnp, lags=9, trend=True, regress=True)
    critical = result.critical
    assert round(float(critical["1%"]), 3) == -4.146
    assert round(float(critical["5%"]), 3) == -3.498
    assert round(float(critical["10%"]), 3) == -3.179


def test_the_table_names_the_real_variable_and_statas_lag_labels(lrgnp) -> None:
    text = str(ws.dfuller(lrgnp, lags=9, trend=True, regress=True))
    assert "D.lrgnp |" in text
    # Stata labels the first lag `LD.` and the rest `L2D.` .. `L9D.`
    assert "LD." in text
    assert "L9D." in text
    assert "L10." not in text
    assert "L2D." in text


def test_trend_precedes_the_constant(lrgnp) -> None:
    text = str(ws.dfuller(lrgnp, lags=9, trend=True, regress=True))
    assert text.index("_trend") < text.index("_cons")


def test_the_first_coefficient_matches_stata(lrgnp) -> None:
    """L1.lrgnp is the unit-root coefficient: -.2431874 in Stata."""

    result = ws.dfuller(lrgnp, lags=9, trend=True, regress=True)
    table = getattr(result, "_regression_table")
    names = list(table["names"])
    assert names[1] == "L1."
    index = names.index("L1.") - 1
    assert round(float(table["coefficients"][index]), 7) == -0.2431874
    assert round(float(table["std_errors"][index]), 7) == 0.1053744
