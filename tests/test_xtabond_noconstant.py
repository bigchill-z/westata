"""``xtabond ..., noconstant``: the option only moves the ONE-STEP standard error, by sqrt((n-2)/(n-1)).

Round 134 measured the option and found the coefficient untouched, then recorded a 0.14% standard-error gap as open.
This round identified the factor and closed it.

MEASURED on StataNow 19.5 (60 units x 8 periods, so n = 360):

    xtabond y, lags(1)                b[L.y] .51451699   se .07408087   (+ _cons .04771176)
    xtabond y, lags(1) noconstant     b[L.y] .51451699   se .07397762   (no _cons row)
    xtabond y, lags(1) twostep        b[L.y] .47786337   se .06430624
    ... twostep noconstant            b[L.y] .47786337   se .06430624   IDENTICAL

THE FACTOR: plain/noconstant = 1.001395692 and sqrt(359/358) = 1.001395674 -- agreement to 2e-8, where 358 = 360 - 2
counts BOTH the lag and the suppressed intercept as estimated parameters. So ``noconstant`` multiplies the one-step
VARIANCE by (n-2)/(n-1).

TWO THINGS THAT MAKE THIS EASY TO GET WRONG, and I got the first one wrong:

1. THE DIRECTION. Stata's `noconstant` error is SMALLER (.07398 against .07408), so the variance is multiplied by
   (n-2)/(n-1) < 1. My first patch used ((n-1)/(n-2)) and produced .07418426 -- visibly wrong against both numbers,
   which is how the mistake was caught rather than by re-reading the algebra.

2. THE SCOPE. It applies ONLY to the one-step default covariance. On the two-step estimator the option changes nothing
   at all (`twostep` and `twostep noconstant` are both .47786337 / .06430624), so applying the factor there would have
   broken a currently-exact number.

A SEPARATE CORRECTION FROM ROUND 134 IS ALSO HERE: that round's "estimator disagrees by 6%" finding was MY OWN
fixture error -- building the model from arrays without a constant column. Through ``from_formula("y ~ 1")`` this
package reproduces Stata's .51451699 / .07408087 EXACTLY, so no estimator defect existed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "plain": (0.51451699, 0.07408087),
    "noconstant": (0.51451699, 0.07397762),
    "twostep": (0.47786337, 0.06430624),
}


def _frame(seed: int = 4401, units: int = 60, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, units + 1):
        effect = rng.normal()
        previous = effect / (1.0 - 0.5)
        for period in range(1, periods + 1):
            y = 0.5 * previous + effect * (1.0 - 0.5) + rng.normal() * 0.5
            rows.append((unit, period, y))
            previous = y
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _fit(**kwargs):
    model = ws.PanelAbond.from_formula(
        "y ~ 1", _frame(), entity="id", time="t", lags=1
    )
    return model.fit(**kwargs)


def _pair(fitted) -> tuple[float, float]:
    return (
        float(np.asarray(fitted.params, dtype=float)[0]),
        float(np.asarray(fitted.bse, dtype=float)[0]),
    )


def test_the_plain_estimate_matches_stata() -> None:
    """ALSO THE CORRECTION OF ROUND 134'S FALSE ALARM: through from_formula there is no estimator discrepancy."""

    slope, error = _pair(_fit())
    assert slope == pytest.approx(STATA["plain"][0], abs=1e-8)
    assert error == pytest.approx(STATA["plain"][1], abs=1e-8)


def test_noconstant_is_accepted() -> None:
    assert _fit(noconstant=True) is not None


def test_the_noconstant_error_matches_stata() -> None:
    slope, error = _pair(_fit(noconstant=True))
    assert slope == pytest.approx(STATA["noconstant"][0], abs=1e-8)
    assert error == pytest.approx(STATA["noconstant"][1], abs=1e-8)


def test_the_coefficient_does_not_move() -> None:
    """MEASURED: .51451699 either way, and in fact BIT-IDENTICAL. An implementation that changed the point
    estimate would be fitting a different model, which is not what Stata does here."""

    assert _pair(_fit(noconstant=True))[0] == _pair(_fit())[0]


def test_the_factor_is_the_right_way_round() -> None:
    """THE MISTAKE I MADE: (n-1)/(n-2) produced .07418426, LARGER than plain. Stata's noconstant error is SMALLER, so
    the variance is scaled by (n-2)/(n-1). This test fails on the inverted patch."""

    assert _pair(_fit(noconstant=True))[1] < _pair(_fit())[1]


def test_the_two_step_estimate_is_unaffected() -> None:
    """THE SCOPE: on the two-step estimator Stata reports the SAME numbers with and without noconstant, so the factor
    must not be applied there."""

    plain_two = _pair(_fit(twostep=True))
    nocon_two = _pair(_fit(twostep=True, noconstant=True))
    assert plain_two[0] == pytest.approx(nocon_two[0], abs=0.0)
    assert plain_two[1] == pytest.approx(nocon_two[1], abs=0.0)


def test_the_two_step_numbers_still_match_stata() -> None:
    slope, error = _pair(_fit(twostep=True))
    assert slope == pytest.approx(STATA["twostep"][0], abs=1e-8)
    assert error == pytest.approx(STATA["twostep"][1], abs=1e-8)


def test_a_formula_without_a_constant_still_fits() -> None:
    """`y ~ -1` gives a zero-width design; the estimator must not require a constant column, because the intercept is
    a nuisance the GMM moment conditions handle separately."""

    model = ws.PanelAbond.from_formula(
        "y ~ -1", _frame(), entity="id", time="t", lags=1
    )
    fitted = model.fit()
    assert np.isfinite(float(np.asarray(fitted.params, dtype=float)[0]))
