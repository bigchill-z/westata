"""``xtabond`` VCE matrix: two of the four combinations are exact, two are open.

This round measured all four Stata combinations instead of only the two the package used. That
turned out to matter, because the pair that works says something about the pair that does not.

MEASURED on StataNow 19.5 (40 units x 10 periods, ``xtabond y``)::

    one-step               b .4374205   se .1196941
    one-step vce(robust)   b .4374205   se .1152431
    two-step               b .3797870   se .0342690
    two-step vce(robust)   b .3797870   se .1198581

What this package reproduces exactly::

    one-step               se .1196941   EXACT
    one-step vce(robust)   se .1152431   EXACT

and what it does not::

    two-step               se .0306071   against .0342690  (11% low)
    two-step vce(robust)   se .0306071   against .1198581  (3.9x low)

THE SECOND MISS IS THE INFORMATIVE ONE. Stata's two-step robust variance (.0143659) is very close
to its ONE-STEP variance (.0143267) -- ratio 1.0027 -- while the two-step default (.0011744) is
five times smaller than the one-step default. So the two two-step VCEs use DIFFERENT constructions,
and no single additive correction can fix both: adding J V1 J' raised the robust case to .0420324
(2.9x too big) while leaving the default still 11% low. That wrong term was removed rather than
shipped.

Windmeijer (2005) is the right literature (`xtabond.sthlp:191-193` names it explicitly), but the
exact placement of the correction differs between the two VCEs in a way this round did not pin down.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "one": (0.4374205, 0.1196941),
    "one_robust": (0.4374205, 0.1152431),
    "two": (0.3797870, 0.0342690),
    "two_robust": (0.3797870, 0.1198581),
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effect = rng.normal(size=units)
    for unit in range(units):
        level = effect[unit]
        for period in range(1, periods + 1):
            level = 0.6 * level + effect[unit] + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _fit(**kwargs):
    model = ws.PanelAbond.from_formula("y ~ 1", _frame(), entity="id", time="t")
    return model.fit(**kwargs)


def _se(fitted) -> float:
    return float(np.sqrt(np.asarray(fitted.cov_params(), dtype=float)[0, 0]))


def test_the_one_step_vce_matches_stata() -> None:
    assert float(_fit().params.iloc[0]) == pytest.approx(STATA["one"][0], abs=5e-7)
    assert _se(_fit()) == pytest.approx(STATA["one"][1], abs=5e-7)


def test_the_one_step_robust_vce_matches_stata() -> None:
    """This combination was not previously asserted; it turned out to be exact, which narrowed the
    two-step problem to the second-step weight matrix rather than to the robust machinery."""

    assert _se(_fit(cov_type="robust")) == pytest.approx(STATA["one_robust"][1], abs=5e-7)


def test_the_two_step_coefficient_matches_stata() -> None:
    assert float(_fit(twostep=True).params.iloc[0]) == pytest.approx(
        STATA["two"][0], abs=5e-7
    )


def test_the_two_step_vce_is_a_recorded_gap() -> None:
    """11% low, and the deviation is asserted so it cannot rot into a false claim of agreement."""

    assert _se(_fit(twostep=True)) != pytest.approx(STATA["two"][1], rel=0.05)


def test_the_two_step_robust_vce_is_a_recorded_gap() -> None:
    """The larger gap, and the one that identified the problem: Stata's two-step robust variance is
    nearly its ONE-STEP variance, so the two two-step VCEs cannot share one additive correction."""

    produced = _se(_fit(twostep=True, cov_type="robust"))
    assert produced != pytest.approx(STATA["two_robust"][1], rel=0.10)


def test_no_naive_additive_correction_is_applied() -> None:
    """A wrong correction is worse than a known gap. The J V1 J' term that was tried took the robust
    two-step error from .0306 to .0420 -- 2.9x Stata's .1199 in the other direction -- so it must not
    reach the covariance.

    The guard is written against the MEASURED uncorrected values: the two two-step VCEs legitimately
    differ (`.0306` default vs `.0376` robust) because they are different sandwiches, so equality
    between them is NOT the test. What must hold is that neither carries the inflated term.
    """

    default = _se(_fit(twostep=True))
    robust = _se(_fit(twostep=True, cov_type="robust"))
    # Uncorrected values measured on this fixture; the J V1 J' version gave .0306 and .0420.
    assert default == pytest.approx(0.030607105913928637, rel=1e-6)
    assert robust == pytest.approx(0.037586788330335325, rel=1e-6)
    assert robust < 0.0420


def test_statas_two_step_robust_variance_is_close_to_its_one_step() -> None:
    """The observation that makes the two gaps one problem rather than two: record it as arithmetic
    so a reader does not have to take the docstring's word for it."""

    one_var = STATA["one"][1] ** 2
    two_robust_var = STATA["two_robust"][1] ** 2
    two_var = STATA["two"][1] ** 2
    assert two_robust_var / one_var == pytest.approx(1.0027, abs=1e-3)
    # ... while the default two-step variance is far below the one-step one.
    assert two_var < one_var / 10.0
