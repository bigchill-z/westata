"""``margins ..., subpop()``: margins for a subpopulation.

``margins.sthlp:384-394`` defines ``subpop([varname] [if])``: "Zero or missing indicates that the
observation be excluded; nonzero or nonmissing, that it be included." Without ``vce(unconditional)``
it "is treated merely as an additional ``if`` qualifier" -- which is what this implements: the margins
average over the selected rows while the model, and therefore the coefficient covariance the delta
method uses, stays the FULL-SAMPLE fit.

WHY THIS MATTERS RATHER THAN BEING A CONVENIENCE: Stata REFUSES ``if`` on ``margins`` --
``margins, dydx(x) if sub==1`` raises ``r(198) option if not allowed`` (measured). ``subpop()`` is the
ONLY route to a subpopulation margin, so without it the feature is simply unavailable.

MEASURED on StataNow 19.5 (300-row logit, ``sub = (x > 0)``, 141 of 300 rows selected), ``dydx(x)``::

    all               0.07947726   se 0.02825673
    subpop(sub)       0.08001633   se 0.02857069

Both the estimate and the standard error move: the point estimate changes because a different mean of
``g'(x b) b`` is taken, and the standard error changes because the gradient is averaged over the
subpopulation while the covariance is untouched.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_ALL = (0.07947726, 0.02825673)
STATA_SUBPOP = (0.08001633, 0.02857069)


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    g = rng.choice([1.0, 2.0, 3.0], size=n, p=[0.6, 0.3, 0.1])
    index = -0.3 + 0.5 * x + np.where(g == 2, 0.4, np.where(g == 3, 0.9, 0.0))
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    return pd.DataFrame(
        {"y": y, "x": x, "g": g, "sub": (x > 0).astype(float)}
    )


@pytest.fixture(scope="module")
def logit_result():
    return ws.Logit.from_formula("y ~ x + C(g)", _frame()).fit()


def _fit(logit_result, **kwargs):
    return ws.margins(logit_result, dydx="x", **kwargs)


def test_the_full_sample_margin_matches_stata(logit_result) -> None:
    row = _fit(logit_result)
    assert float(row.estimate) == pytest.approx(STATA_ALL[0], rel=1e-6)
    assert float(row.std_err) == pytest.approx(STATA_ALL[1], rel=1e-6)


def test_the_subpopulation_margin_matches_stata(logit_result) -> None:
    row = _fit(logit_result, subpop="sub")
    assert float(row.estimate) == pytest.approx(STATA_SUBPOP[0], rel=1e-6)
    assert float(row.std_err) == pytest.approx(STATA_SUBPOP[1], rel=1e-6)


def test_subpop_changes_both_the_estimate_and_the_standard_error(logit_result) -> None:
    """A guard: if `subpop` were parsed and dropped the two rows would coincide."""

    full = _fit(logit_result)
    subset = _fit(logit_result, subpop="sub")
    assert abs(float(full.estimate) - float(subset.estimate)) > 1e-5
    assert abs(float(full.std_err) - float(subset.std_err)) > 1e-6


def test_an_indicator_named_by_column_equals_the_equivalent_array(logit_result) -> None:
    frame = _frame()
    by_name = _fit(logit_result, subpop="sub")
    by_array = _fit(logit_result, subpop=frame["sub"].to_numpy(dtype=float))
    np.testing.assert_allclose(
        [float(by_name.estimate), float(by_name.std_err)],
        [float(by_array.estimate), float(by_array.std_err)],
        rtol=1e-12,
    )


def test_a_boolean_mask_is_accepted(logit_result) -> None:
    frame = _frame()
    mask = frame["sub"].to_numpy(dtype=float) != 0.0
    row = _fit(logit_result, subpop=mask)
    assert float(row.estimate) == pytest.approx(STATA_SUBPOP[0], rel=1e-6)


def test_missing_values_exclude_the_observation(logit_result) -> None:
    """`margins.sthlp:388` -- zero OR MISSING excludes, so a NaN must not behave like a large value."""

    frame = _frame()
    indicator = frame["sub"].to_numpy(dtype=float).copy()
    indicator[:5] = np.nan
    row = _fit(logit_result, subpop=indicator)
    assert np.isfinite(float(row.estimate))


def test_an_unknown_subpop_variable_is_refused_by_name(logit_result) -> None:
    with pytest.raises(ConsistencyError, match="not in the model data"):
        _fit(logit_result, subpop="nope")


def test_a_wrong_length_indicator_is_refused(logit_result) -> None:
    with pytest.raises(ConsistencyError, match="entries but the design"):
        _fit(logit_result, subpop=np.ones(7))


def test_an_empty_subpopulation_is_refused(logit_result) -> None:
    """Selecting nothing leaves the margin undefined -- raise rather than return NaN."""

    frame = _frame()
    with pytest.raises(ConsistencyError, match="selected no observations"):
        _fit(logit_result, subpop=np.zeros(len(frame)))
