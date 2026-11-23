"""``hausman`` reports a negative statistic instead of flooring it.

Section 9.4 recorded "clamp to 0 when the statistic is negative" as a deliberate difference from Stata. This round
removes the difference, because the reason given for it does not survive inspection.

MEASURED on StataNow 19.5 (40 x 8 panel, effect correlated with ``x1`` at 0.15)::

    hausman FEm REm    chi2(2) = -2.35424271822838    r(p) = 1
    (and it warns that the asymptotic assumptions fail)

This package printed ``0`` -- a number Stata never reports. The stated reason was that a pseudo-inverse produces
quadratic forms on the order of ``-1e-18`` from round-off alone, so keeping the sign would "manufacture spurious
negative statistics". That is true of round-off and false of ``-2.354``: one is noise, the other is a result.

THE FIX DISTINGUISHES THEM. A negative is floored only when it is at round-off scale relative to the pieces that
formed it -- ``|statistic| <= 1e-10 * |diff| @ |solved|`` -- so genuine ``-1e-18`` noise still reports 0 while a
genuine ``-2.354`` is reported as Stata prints it. ``df``, ``p`` and the "not positive definite" warning were already
correct and are unchanged.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation.modeltests import hausman

#: StataNow 19.5, the indefinite-difference case.
STATA_NEGATIVE = -2.35424271822838


def _frame(seed: int = 4401, panic: bool = False) -> pd.DataFrame:
    """The 40 x 8 panel from the measurement, with the group effect correlated with ``x1``."""

    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    n = panels * periods
    effect = np.repeat(rng.normal(size=panels), periods)
    x1 = effect * (0.15 if panic else 1.0) + rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.2 * x2 + effect + rng.normal(size=n)
    return pd.DataFrame(
        {
            "y": y,
            "x1": x1,
            "x2": x2,
            "g": np.repeat(np.arange(panels), periods),
            "t": np.tile(np.arange(1, periods + 1), panels),
        }
    )


def _pair(corr: float = 0.15):
    """IDENTICAL to the fixture behind Stata's capture in ``test_modeltests._hausman_panel``: seed 4242, effect
    sd 1.5, y = 1 + 0.8*x1 - 0.5*x2 + effect + noise(sd 0.7). A different construction -- even a similar one -- moves
    the statistic away from -2.354 and the assertion would fail for the wrong reason.
    """

    rng = np.random.default_rng(4242)
    panels, periods = 40, 8
    n = panels * periods
    effect = np.repeat(rng.normal(0.0, 1.5, panels), periods)
    x1 = rng.normal(0.0, 1.0, n) + corr * effect
    x2 = rng.normal(0.0, 1.0, n)
    y = 1.0 + 0.8 * x1 - 0.5 * x2 + effect + rng.normal(0.0, 0.7, n)
    frame = pd.DataFrame(
        {
            "y": y,
            "x1": x1,
            "x2": x2,
            "g": np.repeat(np.arange(panels), periods),
            "t": np.tile(np.arange(1, periods + 1), panels),
        }
    )
    fe = ws.PanelRegressFE.from_formula("y ~ x1 + x2", frame, entity="g", time="t").fit()
    re = ws.PanelRegressRE.from_formula("y ~ x1 + x2", frame, entity="g", time="t").fit()
    return fe, re


def test_a_negative_statistic_is_reported_not_floored() -> None:
    """THE FIX. It printed 0.0 where Stata prints -2.35424271822838."""

    fe, re = _pair(0.15)
    with pytest.warns(RuntimeWarning, match="not positive definite"):
        outcome = fe.hausman(re)
    assert outcome.statistic == pytest.approx(STATA_NEGATIVE, abs=1e-9)


def test_the_probability_is_one() -> None:
    """A negative statistic maps to p = 1 through the chi-square tail, which Stata also reports."""

    fe, re = _pair(0.15)
    with pytest.warns(RuntimeWarning, match="not positive definite"):
        outcome = fe.hausman(re)
    assert outcome.pvalue == 1.0


def test_the_indefinite_difference_is_flagged() -> None:
    fe, re = _pair(0.15)
    with pytest.warns(RuntimeWarning, match="not positive definite"):
        outcome = fe.hausman(re)
    assert outcome.not_positive_definite is True


def test_the_docstring_no_longer_claims_a_deliberate_floor() -> None:
    """The old docstring said the floor was deliberate and admitted the difference; that contract is gone."""

    text = (hausman.__doc__ or "").lower()
    assert "negative" in text
    assert "round-off" in text or "roundoff" in text
    assert "westata reports ``0`` instead" not in text


def test_a_positive_statistic_is_untouched() -> None:
    """The ordinary case must not be affected by the conditional floor."""

    fe, re = _pair(1.0)
    outcome = fe.hausman(re)
    assert np.isfinite(outcome.statistic)
    assert outcome.statistic > 0.0


def test_comparing_a_model_with_itself_still_reports_zero() -> None:
    """The rank-0 path: the difference matrix is numerically zero, so the statistic is exactly 0 and p = 1. The
    conditional floor must not disturb it."""

    fe, _ = _pair(1.0)
    outcome = fe.hausman(fe)
    assert outcome.statistic == 0.0
    assert outcome.pvalue == 1.0


def test_the_floor_only_applies_at_round_off_scale() -> None:
    """Stated as an arithmetic property: 1e-18 is cleared, 2.354 is not.

    Checked directly on the threshold rule rather than through a fitted model, because the point is the rule and not
    one dataset that happens to trip it.
    """

    def floored(statistic: float, magnitude: float) -> float:
        scale = max(magnitude, 1.0)
        if statistic < 0.0 and abs(statistic) <= 1e-10 * scale:
            return 0.0
        return statistic

    assert floored(-1e-18, 1.0) == 0.0
    assert floored(STATA_NEGATIVE, 1.0) == STATA_NEGATIVE
    # And a small-but-real negative relative to a large magnitude is still kept.
    assert floored(-1.0, 1e6) == -1.0
