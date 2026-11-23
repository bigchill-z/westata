"""``estat bgodfrey ..., small``: the same statistic reported as an F, with the F's own probability.

Section 9.5 records ``small`` as missing. It is implemented this round, and the p-value turned out to be the part that
matters.

MEASURED on StataNow 19.5 (``regress y x`` on a 200-row series, k = 2, then ``estat bgodfrey``)::

    lags(p)  |          chi2               df                 Prob > chi2
       1     |          6.133               1                   0.0133

    lags(p)  |             F               df                    Prob > F
       1     |          6.133           (  1,  197 )              0.0141

THE STATISTIC IS THE SAME NUMBER. What changes is the DISTRIBUTION it is referred to: chi2(1) gives 0.0133, F(1, 197)
gives 0.0141, and Stata prints the latter. An implementation that swapped the label and the df but kept
``chi2.sf`` would print a correct F beside a probability that belongs to a different distribution -- and both numbers
are plausible, so nothing would look wrong.

THE DENOMINATOR DF IS ``n - k - p``, not ``n - p`` and not ``n - 2p``. The auxiliary regression puts the residuals on
the original regressors PLUS p lagged residuals, so its residual df is 200 - 2 - 1 = 197. Measured against Stata's
printed "(  1,  197 )"; the two wrong forms would give 199 and 198, both of which look like ordinary degrees of
freedom.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws

#: StataNow 19.5 (`regress y x`, n = 200, k = 2, p = 1).
STATA_CHI2 = (6.133, 1, 0.0133)
STATA_F = (6.133, (1, 197), 0.0141)


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    time = np.arange(1, n + 1)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * np.sin(time / 5.0) + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "t": time})


def _fit():
    return ws.Regress.from_formula("y ~ x", _frame()).fit()


def _test(**kwargs):
    return ws.estat_bgodfrey(_fit(), time="t", **kwargs)


def test_small_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _test(small=True).rows[0].chi2 > 0.0


def test_the_statistic_is_unchanged() -> None:
    """`small` changes the reference distribution, not the test statistic."""

    assert _test(small=True).rows[0].chi2 == pytest.approx(_test().rows[0].chi2, rel=1e-12)


def test_the_default_matches_stata() -> None:
    row = _test().rows[0]
    assert row.chi2 == pytest.approx(STATA_CHI2[0], abs=5e-4)
    assert row.df == STATA_CHI2[1]
    assert row.pvalue == pytest.approx(STATA_CHI2[2], abs=5e-5)


def test_the_small_pvalue_is_the_F_probability_and_matches_stata() -> None:
    """THE POINT OF THE ROUND. The same 6.133 gives 0.0133 under chi2(1) and 0.0141 under F(1, 197)."""

    row = _test(small=True).rows[0]
    assert row.pvalue == pytest.approx(STATA_F[2], abs=5e-5)
    # And explicitly NOT the chi2 tail, which is what a half-done implementation would leave behind.
    assert row.pvalue != pytest.approx(float(stats.chi2.sf(row.chi2, 1)), abs=5e-5)


def test_the_pvalue_agrees_with_an_independent_F_computation() -> None:
    """Verified arithmetically, so it does not depend on transcribing Stata's digits."""

    result = _test(small=True)
    row = result.rows[0]
    expected = float(stats.f.sf(row.chi2, row.df, result.nobs - result.n_params - row.df))
    assert row.pvalue == pytest.approx(expected, rel=1e-12)


def test_the_denominator_df_is_n_minus_k_minus_p() -> None:
    """MEASURED against Stata's "(  1,  197 )" on n=200, k=2, p=1. `n - p` would give 199 and `n - 2p` 198."""

    result = _test(small=True)
    row = result.rows[0]
    assert result.nobs == 200
    assert result.n_params == 2
    assert result.nobs - result.n_params - row.df == 197


def test_the_header_switches_to_F() -> None:
    text = str(_test(small=True))
    assert "Prob > F" in text
    assert "Prob > chi2" not in text


def test_the_default_header_stays_chi2() -> None:
    text = str(_test())
    assert "Prob > chi2" in text
    assert "Prob > F" not in text


def test_the_printed_degrees_of_freedom_are_parenthesised() -> None:
    """Stata writes "(  1,  197 )" -- a pair, unlike the single number in the chi2 form."""

    text = str(_test(small=True))
    assert "(  1,  197 )" in text


def test_the_null_hypothesis_line_is_unchanged() -> None:
    assert "H0: no serial correlation" in str(_test(small=True))


def test_small_works_with_multiple_lags() -> None:
    """Each row gets its own p-value from the same distribution family; a single-lag implementation would not show
    this."""

    result = _test(lags=[1, 2, 3], small=True)
    assert len(result.rows) == 3
    for row in result.rows:
        expected = float(
            stats.f.sf(row.chi2, row.df, result.nobs - result.n_params - row.df)
        )
        assert row.pvalue == pytest.approx(expected, rel=1e-12)
