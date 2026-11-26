"""``rcm``: the ATT was computed from a PREDICTOR series, so it never saw the outcome.

This is the most serious defect the audit work has turned up, and the probe that found it is four lines long.

THE BUG. The unit-by-period pivot was built from ``x[:, 0]`` -- the FIRST PREDICTOR -- instead of the response:

    primary = x[:, 0]        # before
    primary = y              # after

Every series the estimator uses (the treated unit's pre- and post-period paths, and each donor's pre-period path)
came out of that lookup, so ``target_post`` was a PREDICTOR path and ``att = mean(target_post - predicted)`` compared
a predictor against a fit of the same predictor column. The treatment outcome was never read.

THE FALSIFYING PROBE, which is now a test: shift the treated unit's POST-PERIOD OUTCOME by a constant and see whether
att moves. Before the fix it did not move AT ALL:

    no treatment injected    att  .400822
    +3 on the treated unit   att  .400822     difference exactly 0.0
    Stata, same data         e(att) 2.7647101

After the fix:

    no treatment injected    att -.3018452071
    +3 on the treated unit   att  2.6981547929     difference exactly 3.0000000000

The difference is 3.0 to ten decimal places, which is the only thing that proves att is now a function of the
post-treatment outcome. The remaining gap against Stata (2.6982 vs 2.7647) is a donor-selection difference, not the
defect this file is about.

WHY NO EXISTING TEST CAUGHT IT: the previous tests compared att against a stored number computed by this same code.
A self-consistent wrong answer passes that. Only shifting the data and watching the estimate respond separates them.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, units: int = 10, periods: int = 24) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    common = np.cumsum(rng.normal(size=periods) * 0.5)
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            rows.append(
                (
                    unit,
                    period,
                    common[period - 1] + rng.normal() * 0.3 + unit * 0.1,
                    rng.normal(),
                )
            )
    return pd.DataFrame(rows, columns=["id", "t", "y", "x1"])


def _fit(frame: pd.DataFrame):
    return ws.RegressionControlMethod(
        frame["y"],
        frame[["x1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=19,
    ).fit()


def test_att_responds_to_a_shift_in_the_treated_outcome() -> None:
    """THE FIX, stated as the property that was false before: shifting the treated unit's post-period outcome by a
    constant must shift att by that constant."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 1) & (treated["t"] >= 19), "y"] += 3.0
    shifted = _fit(treated)
    assert float(shifted.att) - float(base.att) == pytest.approx(3.0, abs=1e-8)


def test_the_shift_is_exact_to_ten_decimals() -> None:
    """A tolerance loose enough to pass a coincidentally-close answer would defeat the point."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 1) & (treated["t"] >= 19), "y"] += 3.0
    assert float(_fit(treated).att) - float(base.att) == pytest.approx(3.0, abs=1e-10)


def test_att_is_not_invariant_to_the_treatment() -> None:
    """The minimal statement of the old bug: att was EXACTLY unchanged, to every digit."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 1) & (treated["t"] >= 19), "y"] += 3.0
    assert abs(float(_fit(treated).att) - float(base.att)) > 1e-6


def test_shifting_a_control_unit_does_not_move_att_by_the_same_amount() -> None:
    """A guard in the other direction: att must be driven by the TREATED unit, so moving a donor's outcome must not
    shift it by the full constant."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 2) & (treated["t"] >= 19), "y"] += 3.0
    assert abs(
        float(_fit(treated).att) - float(base.att) - 3.0
    ) > 0.5


def test_the_actual_series_carries_the_treated_outcome() -> None:
    """`actual` is the treated unit's own post-period path; after the fix it must move with the outcome."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 1) & (treated["t"] >= 19), "y"] += 3.0
    shift = np.asarray(_fit(treated).actual, dtype=float) - np.asarray(
        base.actual, dtype=float
    )
    assert np.allclose(shift, 3.0, atol=1e-10)


def test_the_donor_paths_still_come_from_the_response() -> None:
    """The donor columns are built from the same lookup, so a fix that only corrected the target would leave the
    prediction wrong. Shifting ONE donor's pre-period must change the fit."""

    base = _fit(_frame())
    treated = _frame()
    treated.loc[(treated["id"] == 2) & (treated["t"] < 19), "y"] += 2.0
    assert float(_fit(treated).att) != pytest.approx(float(base.att), abs=1e-9)


def test_the_result_remains_well_formed() -> None:
    """The fix must not disturb the shape of the answer: six post-periods, eighteen pre-periods."""

    fitted = _fit(_frame())
    assert len(np.asarray(fitted.actual, dtype=float)) == 6
    assert len(np.asarray(fitted.predicted, dtype=float)) == 6
    assert len(np.asarray(fitted.pre_years, dtype=float)) == 18
