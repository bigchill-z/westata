"""``rcm(..., method=)``: validated, and ``lasso`` now implemented as a real alternative.

HISTORY, because the test file it replaces asserted the opposite.

ROUND 268 measured that ``method`` was STORED AND NEVER READ -- ``forward``, ``lasso`` and ``totally_bogus`` all returned
the identical ``att`` 0.26382515 -- and the fix at the time was to REFUSE anything but ``forward``, since returning the
forward-search number under the name "lasso" would be off by a factor of 2.4 against Stata's .58500067.

THIS ROUND implements lasso, so the refusal tests became wrong and are replaced here. The refusals that remain are the
ones that should: an unknown method is still rejected, with the implemented set named.

WHAT LASSO DOES HERE: fits an L1-penalised regression of the treated unit's PRE-period path on the donor paths via
``LassoCV`` and keeps the donors whose coefficient survives. It does NOT reproduce Stata's internal cross-validation grid,
so the selected donor set can differ and with it the att:

    Stata     forward .24171544   method(lasso) .58500067
    ours      forward .26382515   method(lasso) .36685103

The two paths in THIS package differ from each other (and pick different donor sets), which is the property that proves
the option is being read. Matching Stata's lasso number exactly would require its CV grid, which is not documented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, 11):
        effect = rng.normal() * 0.3
        for period in range(1, 21):
            rows.append((unit, period, effect, rng.normal()))
    frame = pd.DataFrame(rows, columns=["unit", "t", "a", "x"])
    frame["y"] = (
        1.0
        + 0.5 * ((frame["unit"] == 1) & (frame["t"] >= 11))
        + 0.4 * frame["x"]
        + frame["a"]
        + rng.normal(size=len(frame)) * 0.2
    )
    return frame


def _fit(method: str = "forward"):
    return ws.Rcm.from_variables(
        outcome="y",
        data=_frame(),
        predictors=["x"],
        unit="unit",
        time="t",
        treated_unit=1,
        treatment_period=11,
        method=method,
    ).fit()


def test_forward_still_works() -> None:
    assert np.isfinite(float(_fit("forward").att))


def test_lasso_is_now_implemented() -> None:
    """THE FEATURE. Round 268 refused this; it now runs."""

    assert np.isfinite(float(_fit("lasso").att))


def test_lasso_and_forward_give_different_answers() -> None:
    """THE PROOF THAT method IS READ. Before round 268 these were identical at .26382515."""

    forward = float(_fit("forward").att)
    lasso = float(_fit("lasso").att)
    assert abs(forward - lasso) > 1e-6


def test_lasso_selects_a_different_donor_set() -> None:
    """The mechanism, not just the number: lasso penalises, so it keeps fewer donors."""

    forward = tuple(_fit("forward").predictors)
    lasso = tuple(_fit("lasso").predictors)
    assert forward != lasso
    assert len(lasso) <= len(forward)


def test_lasso_keeps_at_least_one_donor() -> None:
    """An empty set would predict the treated unit by its own pre-period mean -- a different estimator, not a lasso one."""

    assert len(tuple(_fit("lasso").predictors)) >= 1


def test_an_unknown_method_is_still_refused() -> None:
    """The refusal that should survive: a name nobody implemented."""

    with pytest.raises(UnsupportedError, match="totally_bogus"):
        _fit("totally_bogus")


def test_the_refusal_names_the_two_implemented_methods() -> None:
    with pytest.raises(UnsupportedError) as caught:
        _fit("totally_bogus")
    text = str(caught.value)
    assert "forward" in text
    assert "lasso" in text


def test_lasso_is_reproducible() -> None:
    """LassoCV is deterministic given the data, so two runs must agree exactly."""

    first = float(_fit("lasso").att)
    second = float(_fit("lasso").att)
    assert first == pytest.approx(second, abs=1e-12)


def test_criterion_is_still_validated() -> None:
    with pytest.raises(Exception):
        ws.Rcm.from_variables(
            outcome="y",
            data=_frame(),
            predictors=["x"],
            unit="unit",
            time="t",
            treated_unit=1,
            treatment_period=11,
            criterion="not_a_criterion",
        ).fit()


def test_lasso_respects_max_predictors() -> None:
    """`max_predictors` caps the lasso set the same way it caps the forward search."""

    fitted = ws.Rcm.from_variables(
        outcome="y",
        data=_frame(),
        predictors=["x"],
        unit="unit",
        time="t",
        treated_unit=1,
        treatment_period=11,
        method="lasso",
        max_predictors=1,
    ).fit()
    assert len(tuple(fitted.predictors)) <= 1
