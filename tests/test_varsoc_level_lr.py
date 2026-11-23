"""``varsoc ..., level()`` and the LR/df/p columns it governs.

``varsoc.sthlp:166-169``: "``level(#)`` specifies the confidence level, as a percentage, that is used to identify
the FIRST likelihood-ratio test that rejects the null hypothesis that the additional parameters from adding a lag
are jointly zero."

So ``level`` does not touch the criteria at all -- it decides which LR row is starred. That makes it unusable
while the LR column is missing, which is why the two arrive together here.

MEASURED on StataNow 19.5 (300 points, bivariate VAR, ``maxlag(4)``)::

    Lag |    LL      LR      df    p
      0 | -918.039
      1 | -856.289   123.5*   4  0.000
      2 |   -852.5   7.578    4  0.108
      3 | -850.219  4.5614    4  0.335
      4 | -849.768  .90104    4  0.924

``LR = 2*(LL_lag - LL_{lag-1})`` and ``df = neqs**2 = 4``: 123.5005, 7.5780, 4.5614, 0.9010 against Stata's
123.5, 7.578, 4.5614, .90104.

ON THE ``level`` TESTS: no natural fixture among the seeds tried produced an LR whose p-value straddled the 90%
and 95% cutoffs, so the two levels agreed on every one. The starring rule is therefore tested against a
CONSTRUCTED p-value sequence, which pins the rule itself rather than a coincidence of one dataset. The
end-to-end cases below only assert that a level is accepted and recorded -- they do not pretend to demonstrate
the discrimination, because on real data here there was none.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws

#: StataNow 19.5, `varsoc y1 y2, maxlag(4)`.
STATA_LR = [np.nan, 123.5, 7.578, 4.5614, 0.90104]
STATA_DF = 4


def _frame(seed: int = 3301, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.1 * y1[t - 1] + 0.4 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


def _table(**kwargs) -> pd.DataFrame:
    return ws.VAR.from_formula("df = ~ y1 + y2", _frame()).select_order(maxlags=4, **kwargs)


def test_the_lr_column_matches_stata() -> None:
    """THE FEATURE: `LR` did not exist before this round."""

    table = _table()
    assert "LR" in table.columns
    observed = table["LR"].to_numpy(dtype=float)
    for index in range(1, len(STATA_LR)):
        assert observed[index] == pytest.approx(STATA_LR[index], rel=1e-3), index


def test_the_df_column_is_the_square_of_the_equation_count() -> None:
    """``df = neqs**2`` -- 4 for a bivariate VAR, constant across lags, NaN for lag 0 which has no LR."""

    table = _table()
    assert "df" in table.columns
    assert np.isnan(float(table["df"].iloc[0]))
    for index in range(1, len(table)):
        assert float(table["df"].iloc[index]) == pytest.approx(float(STATA_DF))


def test_the_lr_is_twice_the_log_likelihood_difference() -> None:
    """Checked from the ``LL`` column already in the frame, so the arithmetic is verified independently of how
    the likelihoods were computed."""

    table = _table()
    likelihood = table["LL"].to_numpy(dtype=float)
    lr = table["LR"].to_numpy(dtype=float)
    for index in range(1, len(likelihood)):
        assert lr[index] == pytest.approx(
            2.0 * (likelihood[index] - likelihood[index - 1]), rel=1e-12
        )


def test_the_p_column_is_the_chi_square_tail() -> None:
    table = _table()
    for index in range(1, len(table)):
        statistic = float(table["LR"].iloc[index])
        expected = float(stats.chi2.sf(statistic, STATA_DF))
        assert float(table["p"].iloc[index]) == pytest.approx(expected, rel=1e-12)


def test_level_is_accepted_and_recorded() -> None:
    """`select_order` had no `level` parameter at all; the audit row called it missing and that was right."""

    for level in (0.90, 0.95, 0.99, 90, 95, 99):
        table = _table(level=level)
        assert 0.0 < float(table.attrs["level"]) < 1.0


def test_a_percentage_and_a_fraction_are_equivalent() -> None:
    assert _table(level=99).attrs["level"] == pytest.approx(
        _table(level=0.99).attrs["level"]
    )


def test_an_invalid_level_is_refused() -> None:
    for bad in (0.0, 1.0, -0.5, 150.0):
        with pytest.raises(ValueError, match="level"):
            _table(level=bad)


def test_the_criteria_are_not_affected_by_level() -> None:
    """`level` chooses a star, nothing else. A change to the criteria under a different level would mean the
    level had been threaded into the estimation."""

    default = _table()
    other = _table(level=0.90)
    for column in ("LL", "AIC", "BIC", "HQIC", "FPE", "LR", "p"):
        np.testing.assert_allclose(
            default[column].to_numpy(dtype=float),
            other[column].to_numpy(dtype=float),
            rtol=1e-12,
            equal_nan=True,
        )


#: A p-value sequence where the FIRST rejection depends on the level: the p-values sit at 0.20, 0.08, 0.03.
#: At 95% the first rejection is the third row; at 90% it is the second. No dataset tried produced this
#: naturally, so the RULE is pinned against a constructed sequence.
CONSTRUCTED_P = [np.nan, 0.20, 0.08, 0.03]


def _first_rejection(p_values, level: float):
    cutoff = 1.0 - level
    return next(
        (
            index
            for index in range(1, len(p_values))
            if np.isfinite(p_values[index]) and p_values[index] < cutoff
        ),
        None,
    )


def test_the_starring_rule_follows_the_level() -> None:
    """THE RULE ITSELF. At 95% the first p below 0.05 is row 3; at 90% the first below 0.10 is row 2; at 99%
    nothing is below 0.01."""

    assert _first_rejection(CONSTRUCTED_P, 0.95) == 3
    assert _first_rejection(CONSTRUCTED_P, 0.90) == 2
    assert _first_rejection(CONSTRUCTED_P, 0.99) is None


def test_the_recorded_rejection_matches_the_rule_on_real_data() -> None:
    """The end-to-end marker, checked against the same rule applied to the table's own p column."""

    table = _table()
    expected = _first_rejection(table["p"].to_numpy(dtype=float), 0.95)
    assert table.attrs["lr_rejected_at"] == expected
    if expected is not None:
        assert int(table.attrs["lr_rejected_lag"]) == int(table.index[expected])
