"""``test ..., df(#)``: override the denominator degrees of freedom, not the statistic.

Audit 9.3 recorded ``df()`` as missing on ``test``. ``testnl`` already had it -- with the same semantics -- so the
defect was an asymmetry between two commands that Stata treats the same way.

MEASURED on StataNow 19.5 (``regress y x1 x2``, 200 observations, then ``test x1 = 0``):

    default       F(  1,   197) = 51.86     Prob > F = 0.0000
    df(1)         F(  1,     1) = 51.86     Prob > F = 0.0878
    df(10)        F(  1,    10) = 51.86     Prob > F = 0.0000

THE STATISTIC IS 51.86 IN ALL THREE. ``df()`` changes only the tail the statistic is read against, which is what
makes it useful when the analytic denominator is not the power a user wants to test at.

Ours reproduces all three: 51.856751 with p 0.000000 / 0.087843 / 0.000029. The ``df(10)`` p-value differs from
``0.0000`` only in the printed precision -- Stata rounds to four decimal places and this package reports the value.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"statistic": 51.86, "default_p": 0.0, "df1_p": 0.0878, "df10_p": 0.0}


def _fitted():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
    return ws.Regress.from_formula(
        "y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})
    ).fit()


def test_the_default_matches_stata() -> None:
    """The fixture guard: the statistic below is only meaningful if the baseline is right."""

    outcome = _fitted().test("x1 = 0")
    assert float(outcome.statistic) == pytest.approx(STATA["statistic"], abs=0.01)
    assert float(outcome.pvalue) == pytest.approx(STATA["default_p"], abs=1e-6)
    assert float(outcome.df_denom) == 197.0


def test_df_is_accepted() -> None:
    """THE FEATURE: `df` was not a parameter."""

    assert _fitted().test("x1 = 0", df=1) is not None


def test_df_changes_the_denominator() -> None:
    assert float(_fitted().test("x1 = 0", df=1).df_denom) == 1.0
    assert float(_fitted().test("x1 = 0", df=10).df_denom) == 10.0


def test_df_does_not_move_the_statistic() -> None:
    """MEASURED: Stata prints F = 51.86 in all three cases. Only the tail changes."""

    fitted = _fitted()
    reference = float(fitted.test("x1 = 0").statistic)
    for value in (1, 5, 10, 197):
        assert float(fitted.test("x1 = 0", df=value).statistic) == pytest.approx(
            reference, abs=0.0
        )


def test_df_one_gives_the_documented_pvalue() -> None:
    """`.0878` is the value Stata prints for `df(1)`, and it is the case that makes the option visible: with a
    denominator of 1 the same F statistic is only marginally significant."""

    assert float(_fitted().test("x1 = 0", df=1).pvalue) == pytest.approx(
        STATA["df1_p"], abs=5e-5
    )


def test_a_smaller_denominator_gives_a_larger_pvalue() -> None:
    """Monotone in the direction a heavier-tailed reference distribution implies; a hard-coded p would not be."""

    fitted = _fitted()
    wide = float(fitted.test("x1 = 0", df=200).pvalue)
    narrow = float(fitted.test("x1 = 0", df=1).pvalue)
    assert narrow > wide


def test_the_default_is_unaffected() -> None:
    """`df=None` must leave the analytic denominator in place."""

    assert float(_fitted().test("x1 = 0", df=None).df_denom) == 197.0


def test_an_invalid_df_is_refused() -> None:
    with pytest.raises(ValueError, match="df"):
        _fitted().test("x1 = 0", df=0)


def test_testnl_takes_the_same_parameter() -> None:
    """The asymmetry that made this a defect rather than a design choice: `testnl` already accepted `df`."""

    assert ws.testnl(_fitted(), "exp(_b[x1]) = 1", df=5) is not None


def test_df_works_with_mtest() -> None:
    """The two options are independent; a `df` that broke the joint row would be worse than not having it."""

    outcome = _fitted().test("x1 x2", mtest="bonferroni", df=10)
    assert isinstance(outcome, dict)
    assert "joint" in outcome
