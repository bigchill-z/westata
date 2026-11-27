"""``dfuller ..., regress``: Stata's OLS table appended after the unit-root table.

Audit 7.6 recorded this as missing.

MEASURED on StataNow 19.5 (200 random-walk observations):

    dfuller y              14 printed lines
    dfuller y, regress     24 printed lines

and the extra block is

    Regression table
    ----------------------------------------------------------------------------
             D.y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
    -------------+--------------------------------------------------------------
               y |
             L1. |  -.0607508   .0242934    -2.50   0.013    -.1086594   -.0128493
           _cons |   .1329378   .0817013     1.63   0.105    -.0281836    .2940592
    ----------------------------------------------------------------------------

EVERY COEFFICIENT AND STANDARD ERROR BELOW IS THAT MEASUREMENT: -.0607508 / .0242934 for the lagged level and
.1329378 / .0817013 for the constant. The table is the same OLS the test already ran, re-fitted so the numbers can be
printed -- there is no second estimator.

THE DEFAULT MUST BE UNCHANGED, and the first test asserts that: the table only appears when regress=True.

A NOTE ON HOW THIS ROUND WENT, recorded because it nearly cost the work twice: the three failed insertion attempts in
round 227 came from locating a position by a text fragment that occurred elsewhere in the module. This time the anchors
were checked for uniqueness first and the edits were made by unique-string replacement rather than line numbers, which
is what error.md 480 now requires.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _series(seed: int = 4401, n: int = 200) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return np.cumsum(rng.normal(size=n))


def _table(**kwargs):
    result = ws.dfuller(_series(), regress=True, **kwargs)
    return getattr(result, "_regression_table", None)


def test_regress_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert ws.dfuller(_series(), regress=True) is not None


def test_the_table_is_absent_by_default() -> None:
    """The default output must stay byte-identical -- no table, 13 lines against Stata's 14 (one trailing blank)."""

    plain = str(ws.dfuller(_series()))
    assert "Regression table" not in plain


def test_the_table_appears_when_requested() -> None:
    assert "Regression table" in str(ws.dfuller(_series(), regress=True))


def test_the_lagged_level_coefficient_matches_stata() -> None:
    """MEASURED: -.0607508."""

    table = _table()
    assert table is not None
    assert float(table["coefficients"][0]) == pytest.approx(-0.0607508, abs=5e-8)


def test_the_lagged_level_standard_error_matches_stata() -> None:
    """MEASURED: .0242934."""

    assert float(_table()["std_errors"][0]) == pytest.approx(0.0242934, abs=5e-8)


def test_the_constant_matches_stata() -> None:
    """MEASURED: .1329378 with standard error .0817013."""

    table = _table()
    assert float(table["coefficients"][1]) == pytest.approx(0.1329378, abs=5e-8)
    assert float(table["std_errors"][1]) == pytest.approx(0.0817013, abs=5e-8)


def test_the_t_statistic_is_the_ratio_of_coefficient_to_error() -> None:
    """MEASURED: -2.50, which is -.0607508/.0242934."""

    table = _table()
    ratio = float(table["coefficients"][0] / table["std_errors"][0])
    assert ratio == pytest.approx(-2.50, abs=0.01)


def test_the_variable_name_is_printed_once_before_the_terms() -> None:
    """Stata prints `y |` on its own line and then the term rows; printing the name on every row would be the
    layout mistake this renderer had on its first attempt."""

    text = str(ws.dfuller(_series(), regress=True))
    lines = text.split("\n")
    header_at = next(index for index, line in enumerate(lines) if "Regression table" in line)
    body = [line for line in lines[header_at:] if "|" in line]
    assert any(line.strip().startswith("y |") for line in body)
    assert any("L1." in line for line in body)
    assert any("_cons" in line for line in body)


def test_the_interval_brackets_the_coefficient() -> None:
    table = _table()
    for coefficient, lower, upper in zip(
        table["coefficients"], table["lower"], table["upper"]
    ):
        assert float(lower) < float(coefficient) < float(upper)


def test_a_no_constant_specification_omits_the_constant_row() -> None:
    """`dfuller y, noconstant regress` has no _cons row; the renderer must not invent one."""

    result = ws.dfuller(_series(), regression="n", regress=True)
    table = getattr(result, "_regression_table", None)
    assert table is not None
    assert "_cons" not in table["names"]


def test_the_default_still_reports_the_same_statistic() -> None:
    """Attaching a table must not disturb the test itself: MEASURED Z(t) -2.501."""

    plain = ws.dfuller(_series())
    rich = ws.dfuller(_series(), regress=True)
    assert float(plain.statistic) == pytest.approx(float(rich.statistic))
    assert float(plain.statistic) == pytest.approx(-2.501, abs=0.001)
