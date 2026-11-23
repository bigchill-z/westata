"""``estat szroeter, mtest(...)``: the value is a correction name, and only adjusted p-values get a star.

Section 9.5 records ``estat szroeter``'s ``mtest`` as fully covered. Two things were wrong: passing a boolean raised
``AttributeError: 'bool' object has no attribute 'lower'``, and the adjusted p-values carried no marker, so a
Bonferroni-corrected table was indistinguishable from a raw one.

MEASURED on StataNow 19.5 (``estat szroeter, rhs mtest(...)`` after a 300-row regression)::

    mtest(noadjust)      x1 | 1.20  1  0.2731      x2 | 1.71  1  0.1911
    mtest(bonferroni)    x1 | 1.20  1  0.5462*     x2 | 1.71  1  0.3823*

TWO DISTINCT FACTS. ``mtest`` takes a NAME -- a bare ``mtest`` fails in Stata with "option mtest incorrectly
specified" (r(198)), so a boolean is not a shorthand for anything. And the star marks a corrected p-value, NOT merely
the presence of an adjusted value: ``noadjust`` also has an "adjusted" slot internally, and printing a star there would
claim a correction that was not made.

The chi2 values are identical across the two methods (1.20 and 1.71) -- only the p-values move, which is the point of
a multiple-testing adjustment.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5: method -> [(variable, chi2, p)].
STATA = {
    "noadjust": [("x1", 1.20, 0.2731), ("x2", 1.71, 0.1911)],
    "bonferroni": [("x1", 1.20, 0.5462), ("x2", 1.71, 0.3823)],
}


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.5 * x1
        + 0.3 * x2
        + (0.4 * np.abs(x1)) * rng.normal(size=n)
        + rng.normal(size=n)
    )
    return ws.Regress.from_formula("y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})).fit()


def _text(method: str) -> str:
    return str(ws.estat_szroeter(_result(), rhs=True, mtest=method))


def _rows(method: str) -> list[str]:
    return [line.strip() for line in _text(method).split("\n") if line.strip().startswith(("x1", "x2"))]


def test_the_statistics_and_p_values_match_stata() -> None:
    for method, expected in STATA.items():
        rows = _rows(method)
        for line, (name, chi2, pvalue) in zip(rows, expected):
            pieces = line.split()
            assert float(pieces[1]) == pytest.approx(chi2, abs=5e-3), name
            assert float(pieces[3].rstrip("*")) == pytest.approx(pvalue, abs=5e-5), name


def test_adjusted_p_values_carry_a_star() -> None:
    """THE FIX. Bonferroni's p-values had no marker."""

    for line in _rows("bonferroni"):
        assert line.endswith("*")


def test_unadjusted_p_values_carry_no_star() -> None:
    """`noadjust` has an internal adjusted slot too; a star there would claim a correction that was not made."""

    for line in _rows("noadjust"):
        assert not line.endswith("*")


def test_a_boolean_mtest_is_refused_with_a_useful_message() -> None:
    """It used to raise `AttributeError: 'bool' object has no attribute 'lower'`, which names neither the parameter
    nor the valid values."""

    with pytest.raises(ValueError, match="correction name"):
        ws.estat_szroeter(_result(), rhs=True, mtest=True)


def test_the_message_lists_the_valid_names() -> None:
    with pytest.raises(ValueError, match="bonferroni"):
        ws.estat_szroeter(_result(), rhs=True, mtest=True)


def test_the_statistic_is_unchanged_by_the_correction() -> None:
    """A multiple-testing adjustment moves p-values, not test statistics."""

    plain = [line.split()[1] for line in _rows("noadjust")]
    adjusted = [line.split()[1] for line in _rows("bonferroni")]
    assert plain == adjusted


def test_bonferroni_p_values_are_larger() -> None:
    """With two variables the correction doubles each p-value, capped at 1."""

    plain = [float(line.split()[3].rstrip("*")) for line in _rows("noadjust")]
    adjusted = [float(line.split()[3].rstrip("*")) for line in _rows("bonferroni")]
    for raw, corrected in zip(plain, adjusted):
        assert corrected >= raw
        # The tolerance is 2e-4 because BOTH sides come from Stata's 4-decimal PRINTED values: 2 * 0.1911 = 0.3822
        # against the printed 0.3823, a half-unit difference in the last place on each of the two numbers involved.
        assert corrected == pytest.approx(min(1.0, 2.0 * raw), abs=2e-4)


def test_the_table_lists_both_variables() -> None:
    assert len(_rows("noadjust")) == 2
