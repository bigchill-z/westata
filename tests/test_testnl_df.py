"""``testnl ..., df(#)``: switches the reference distribution to F, leaving the statistic alone.

Section 9.4 recorded ``df()`` as missing on ``testnl``. It is implemented this round.

MEASURED on StataNow 19.5 (300 rows, ``regress y x1 x2``, then ``testnl _b[x1] = 0.5``)::

    plain       chi2(1) = 2.62      Prob > chi2 = 0.1054
    df(1)       F(1, 1) = 2.62      Prob > F     = 0.3522
    df(10)      F(1, 10) = 2.62     Prob > F     = 0.1364

THE STATISTIC IS 2.62 IN ALL THREE. ``df(#)`` changes which distribution that number is referred to, and therefore the
p-value, and nothing else.

THIS IS NOT THE SAME AS ``lrtest ..., df(#)``, which keeps chi2 and only re-labels the degrees of freedom -- a
distinction worth keeping straight because both options are spelled ``df()``. Checked against both commands rather than
assuming one behaviour for the name.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation import nonlinear

#: StataNow 19.5.
STATA_STATISTIC = 2.62
STATA_P_CHI2 = 0.1054
STATA_P_F1 = 0.3522
STATA_P_F10 = 0.1364


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})).fit()


def _test(**kwargs):
    return nonlinear.testnl(_result(), "_b[x1] = 0.5", **kwargs)


def test_df_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _test(df=1) is not None


def test_the_statistic_is_unchanged_by_df() -> None:
    """2.62 in all three forms -- this is what separates `df(#)` from re-testing."""

    for override in (None, 1, 10, 50):
        assert _test(df=override).statistic == pytest.approx(STATA_STATISTIC, abs=0.005)


def test_the_default_stays_chi2() -> None:
    reported = _test()
    assert reported.distribution == "chi2"
    assert reported.df_denom is None
    assert reported.pvalue == pytest.approx(STATA_P_CHI2, abs=5e-5)


def test_df_switches_to_the_f_distribution() -> None:
    """The header changes from chi2(q) to F(q, df), so the object has to say so."""

    reported = _test(df=10)
    assert reported.distribution == "F"
    assert reported.df_denom == 10.0


def test_the_p_values_match_stata() -> None:
    assert _test(df=1).pvalue == pytest.approx(STATA_P_F1, abs=5e-5)
    assert _test(df=10).pvalue == pytest.approx(STATA_P_F10, abs=5e-5)


def test_the_printed_header_names_the_distribution() -> None:
    assert "F(" in str(_test(df=10))
    assert "Prob > F" in str(_test(df=10))
    assert "chi2(" in str(_test())
    assert "Prob > chi2" in str(_test())


def test_a_larger_denominator_df_moves_the_p_value_down() -> None:
    """Monotone: F(1, 1) is the heaviest tail, and the p-value falls as the denominator grows toward chi2's limit."""

    small = _test(df=1).pvalue
    larger = _test(df=10).pvalue
    chi2_like = _test(df=1e6).pvalue
    assert small > larger > chi2_like
    assert chi2_like == pytest.approx(_test().pvalue, abs=1e-3)


def test_the_constraint_line_is_still_rendered() -> None:
    text = str(_test(df=5))
    assert "_b[x1] = 0.5" in text


def test_df_does_not_disturb_a_joint_test() -> None:
    """Two constraints: the numerator df comes from the constraint count, the denominator from `df()`."""

    reported = nonlinear.testnl(_result(), "_b[x1] = 0.5, _b[x2] = 0.3", df=7)
    assert reported.df == 2.0
    assert reported.df_denom == 7.0
    assert reported.distribution == "F"
