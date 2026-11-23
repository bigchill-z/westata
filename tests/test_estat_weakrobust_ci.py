"""``estat weakrobust ..., ci``: invert the Anderson-Rubin statistic into a weak-instrument-robust interval.

Section 9.6 recorded ``ci`` as missing. It is implemented this round on top of the AR statistic corrected in round 212.

MEASURED on StataNow 19.5 (300 rows, one endogenous regressor, one excluded instrument), at three levels::

    estat weakrobust, ci                 w |  .4614087   .3084069   .6056504      (95%)
    estat weakrobust, ci level(90)       w |  .4614087   .3336293   .5830199
    estat weakrobust, ci level(99)       w |  .4614087   .2583931   .6492844

Ours reproduces all six endpoints to every printed digit.

THE INTERVAL IS THE INVERSION OF THE SAME STATISTIC, and that is what makes it weak-instrument-robust: it is the set
of ``beta`` whose AR statistic does not exceed the critical value. Verified independently of Stata's digits -- at the
reported lower end the statistic equals the critical value (3.841458 against 3.841459 at 95%), and at the point
estimate it is zero.

**THE BRACKETING DIRECTION IS THE WHOLE BUG SURFACE.** The point estimate sits at the MINIMUM, so the ends are where
the statistic RISES to the critical value. My first version searched outward for a point still INSIDE the interval --
which never terminates, so it returned None for every input, including inputs whose endpoints were already known.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5: level -> (lower, upper).
STATA_INTERVALS = {
    0.95: (0.3084069, 0.6056504),
    0.90: (0.3336293, 0.5830199),
    0.99: (0.2583931, 0.6492844),
}
STATA_COEFFICIENT = 0.4614087


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.3 * x + 0.2 * u + 0.8 * z
    y = 1.0 + 0.5 * w + 0.3 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z": z})


def _fit():
    return ws.IV2SLS.from_formula("y ~ 1 + x + [w ~ z]", _frame()).fit()


def _robust(**kwargs):
    return ws.estat_weak_instrument_robust(_fit(), **kwargs)


def test_ci_is_accepted() -> None:
    """THE FEATURE: `ci` and `level` did not exist."""

    assert _robust(ci=True).interval is not None


@pytest.mark.parametrize("level", sorted(STATA_INTERVALS))
def test_the_interval_matches_stata(level: float) -> None:
    interval = _robust(ci=True, level=level).interval
    lower, upper = STATA_INTERVALS[level]
    assert interval[0] == pytest.approx(lower, abs=5e-7)
    assert interval[1] == pytest.approx(upper, abs=5e-7)


def test_the_point_estimate_is_reported_beside_the_interval() -> None:
    """Stata prints it even though only the interval is robust."""

    result = _robust(ci=True)
    assert result.coefficient == pytest.approx(STATA_COEFFICIENT, rel=1e-6)
    assert result.test_name == "w"


def test_the_point_estimate_lies_inside_the_interval() -> None:
    """A structural sanity check that does not depend on Stata: the 2SLS estimate minimises the AR statistic, so it
    must be interior. An interval excluding it would mean the inversion went wrong."""

    for level in STATA_INTERVALS:
        result = _robust(ci=True, level=level)
        lower, upper = result.interval
        assert lower < result.coefficient < upper


def test_a_higher_level_gives_a_wider_interval() -> None:
    """Monotone in the level: 90% inside 95% inside 99%."""

    ninety = _robust(ci=True, level=0.90).interval
    ninety_five = _robust(ci=True, level=0.95).interval
    ninety_nine = _robust(ci=True, level=0.99).interval
    assert ninety_nine[0] < ninety_five[0] < ninety[0]
    assert ninety[1] < ninety_five[1] < ninety_nine[1]


def test_without_ci_the_interval_is_absent() -> None:
    """The default test table must not acquire an interval field."""

    assert _robust().interval is None


def test_the_endpoints_satisfy_the_defining_equation() -> None:
    """Verified arithmetically rather than against Stata's digits: at each endpoint the AR statistic equals the
    critical value of chi2(1) at that level, and at the point estimate it is zero.

    This is the property that makes the interval weak-instrument-robust, and checking it directly means the test does
    not depend on transcribing six numbers correctly.
    """

    from scipy import stats

    frame = _frame()
    response = frame["y"].to_numpy(dtype=float)
    exog = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(dtype=float)])
    endog = frame["w"].to_numpy(dtype=float)
    instruments = frame["z"].to_numpy(dtype=float).reshape(-1, 1)
    restricted = exog
    unrestricted = np.column_stack([exog, instruments])
    samples = response.size

    def statistic(beta: float) -> float:
        adjusted = response - endog * beta
        restricted_coef, *_ = np.linalg.lstsq(restricted, adjusted, rcond=None)
        unrestricted_coef, *_ = np.linalg.lstsq(unrestricted, adjusted, rcond=None)
        rss_restricted = float(((adjusted - restricted @ restricted_coef) ** 2).sum())
        rss_unrestricted = float(((adjusted - unrestricted @ unrestricted_coef) ** 2).sum())
        return (rss_restricted - rss_unrestricted) / (rss_unrestricted / samples)

    result = _robust(ci=True, level=0.95)
    critical = float(stats.chi2.ppf(0.95, 1))
    lower, upper = result.interval
    assert statistic(lower) == pytest.approx(critical, rel=1e-5)
    assert statistic(upper) == pytest.approx(critical, rel=1e-5)
    assert statistic(result.coefficient) == pytest.approx(0.0, abs=1e-8)


def test_the_rendered_block_names_the_interval() -> None:
    text = str(_robust(ci=True))
    assert "Confidence interval robust to weak instruments" in text
    assert "[95% conf. interval]" in text
    # The point estimate and both ends all appear.
    assert "0.4614087" in text
    assert "0.3084069" in text
    assert "0.6056504" in text


def test_the_level_appears_in_the_header() -> None:
    assert "[90% conf. interval]" in str(_robust(ci=True, level=0.90))


def test_the_test_table_is_replaced_not_appended() -> None:
    """`ci` swaps one table for the other; printing both would double the output."""

    text = str(_robust(ci=True))
    assert "Weak-instrument-robust inference" not in text
    assert "chi2(1)" not in text


def test_two_endogenous_regressors_have_no_interval() -> None:
    """With two endogenous regressors the robust region is a surface, not an interval. Returning None keeps the
    caller from printing a one-dimensional answer that would not mean what it looks like."""

    rng = np.random.default_rng(7701)
    n = 300
    x = rng.normal(size=n)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    u = rng.normal(size=n)
    w1 = 0.3 * x + 0.3 * u + 0.8 * z1
    w2 = 0.2 * x + 0.3 * u + 0.7 * z2
    y = 1.0 + 0.4 * w1 + 0.3 * w2 + 0.2 * x + u
    frame = pd.DataFrame({"y": y, "w1": w1, "w2": w2, "x": x, "z1": z1, "z2": z2})
    result = ws.estat_weak_instrument_robust(
        ws.IV2SLS.from_formula("y ~ 1 + x + [w1 + w2 ~ z1 + z2]", frame).fit(), ci=True
    )
    assert result.interval is None
