"""``rdrobust ..., weights()``: sample weights multiply into the kernel weights.

MEASURED on StataNow 19.5 (600 rows, ``h(0.6 0.6)``)::

    rdrobust y x, h(0.6 0.6)              tau -0.0571924028
    rdrobust y x, h(0.6 0.6) weights(w)   tau -0.0593933111

so the option moves the estimate, and ours reproduces the weighted tau to every digit.

THE STANDARD ERROR IS A SEPARATE, ALREADY-RECORDED GAP: ours is 0.0918522784 against Stata's 0.0961649943, and the
UNWEIGHTED case is off by the same kind of margin (0.0969882910 against 0.1030431881) -- round 139 established
that the variance estimator is a different one, with a ratio far from any degrees-of-freedom factor. These tests
therefore pin ``tau`` and the WIRING (that the weights reach the fit at all), not the standard error. Asserting
the weighted SE here would fail for a reason that has nothing to do with this option.

BOTH SPELLINGS WORK: a column name and a bare array, matching the convention used elsewhere in this package.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_TAU = -0.0571924028
STATA_TAU_WEIGHTED = -0.0593933111
#: Recorded, not asserted against: the variance estimator gap from round 139.
STATA_SE_WEIGHTED = 0.0961649943


def _frame(seed: int = 7001, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return pd.DataFrame({"y": y, "x": x, "w": rng.uniform(0.5, 2.0, n)})


def _fit(**kwargs):
    return ws.RDRobust.from_variables("y", "x", _frame(), bandwidth=0.6, **kwargs).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    assert float(_fit().tau) == pytest.approx(STATA_TAU, rel=1e-9)


def test_the_weighted_estimate_matches_stata() -> None:
    """THE FEATURE: `weights=` did not exist before this round."""

    assert float(_fit(weights="w").tau) == pytest.approx(STATA_TAU_WEIGHTED, rel=1e-9)


def test_the_weights_actually_change_the_estimate() -> None:
    """A guard: if the weights were parsed and dropped, both fits would return the unweighted value."""

    plain = float(_fit().tau)
    weighted = float(_fit(weights="w").tau)
    assert abs(weighted - plain) > 1e-4


def test_a_column_name_and_an_array_agree() -> None:
    frame = _frame()
    by_name = ws.RDRobust.from_variables("y", "x", frame, bandwidth=0.6, weights="w").fit()
    by_array = ws.RDRobust.from_variables(
        "y", "x", frame, bandwidth=0.6, weights=frame["w"].to_numpy()
    ).fit()
    assert float(by_name.tau) == pytest.approx(float(by_array.tau), rel=1e-14)


def test_uniform_weights_reduce_to_the_unweighted_fit() -> None:
    """THE MECHANISM CHECK. Weights of all 1.0 must leave the estimate untouched, which is what distinguishes
    "multiplied into the kernel" from "used for something else"."""

    frame = _frame()
    plain = ws.RDRobust.from_variables("y", "x", frame, bandwidth=0.6).fit()
    unit = ws.RDRobust.from_variables(
        "y", "x", frame, bandwidth=0.6, weights=np.ones(len(frame))
    ).fit()
    assert float(unit.tau) == pytest.approx(float(plain.tau), rel=1e-12)


def test_scaling_all_weights_leaves_the_estimate_unchanged() -> None:
    """A weighted least-squares fit is invariant to a common scale, so doubling every weight must not move tau.
    This is the property that distinguishes a correct implementation from one that, say, normalises wrongly or
    uses the weights as frequency counts."""

    frame = _frame()
    once = ws.RDRobust.from_variables("y", "x", frame, bandwidth=0.6, weights="w").fit()
    doubled = ws.RDRobust.from_variables(
        "y", "x", frame, bandwidth=0.6, weights=frame["w"].to_numpy() * 2.0
    ).fit()
    assert float(doubled.tau) == pytest.approx(float(once.tau), rel=1e-12)


def test_a_missing_weight_column_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        ws.RDRobust.from_variables(
            "y", "x", _frame(), bandwidth=0.6, weights="nope"
        )


def test_the_standard_error_gap_is_recorded_not_asserted() -> None:
    """Kept as a note rather than an assertion: the weighted SE differs from Stata's for the same reason the
    unweighted one does (round 139), so pinning it here would make this file fail over an unrelated defect."""

    weighted = _fit(weights="w")
    assert np.isfinite(float(weighted.se))
    assert abs(float(weighted.se) - STATA_SE_WEIGHTED) / STATA_SE_WEIGHTED < 0.1
