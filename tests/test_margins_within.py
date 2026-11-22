"""``margins ..., within()``: margins over nested designs.

``margins.sthlp:399-406``: ``within(varlist)`` "allows for nested designs" and holds "the nesting
variable(s) over which margins are to be estimated". It groups by the JOINT values, which is what makes
a nested design work -- with ``grp`` and ``sub`` nested inside it the margins come out per
``(grp, sub)`` pair, not merely per ``grp``.

MEASURED on StataNow 19.5 (4 groups x 2 nested levels, both modelled as covariates)::

    margins, within(grp)       ->  0.51666666  0.51666667  0.56666666  0.64999998
    margins, within(grp sub)   ->  0.46666667  0.56666667  0.5  0.6  0.7  0.53333333  0.6  0.8

TWO THINGS THE MEASUREMENTS ESTABLISHED:

* ``within(grp)`` with ONE variable is byte-identical to ``over(grp)``. The option exists for the
  multi-variable case; the single-variable agreement is what certifies the grouping rule.
* the variables must be MODEL COVARIATES. ``margins, within(sub)`` on a model without ``i.sub``
  raises ``r(111) factor sub not found in list of covariates``.

This package only ever supported a single ``over`` variable, so the nested form was unreachable before.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, `margins, within(grp sub)` on `logit y i.grp i.sub x`.
STATA_NESTED = (
    0.46666667,
    0.56666667,
    0.5,
    0.6,
    0.7,
    0.53333333,
    0.6,
    0.8,
)


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 240
    x = rng.normal(size=n)
    grp = np.repeat([1, 2, 3, 4], 60)
    sub = np.tile(np.repeat([1, 2], 30), 4) + (grp - 1) * 10
    index = (
        -0.3
        + 0.5 * x
        + 0.3 * (grp == 2)
        + 0.6 * (grp == 3)
        + 0.9 * (grp == 4)
        + 0.2 * (sub % 10 == 2)
    )
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    return pd.DataFrame({"y": y, "x": x, "grp": grp, "sub": sub})


@pytest.fixture(scope="module")
def logit_result():
    return ws.Logit.from_formula("y ~ x + C(grp) + C(sub)", _frame()).fit()


def test_the_nested_margins_match_stata(logit_result) -> None:
    rows = ws.margins(logit_result, within=["grp", "sub"])
    assert len(rows) == len(STATA_NESTED)
    for row, expected in zip(rows, STATA_NESTED):
        assert float(row.estimate) == pytest.approx(expected, rel=1e-6)


def test_one_within_variable_equals_over(logit_result) -> None:
    """The invariant that certifies the grouping rule.

    `within()` exists for the MULTI-variable case; with a single variable it must reproduce `over()`
    exactly, and Stata does the same.
    """

    by_over = [float(row.estimate) for row in ws.margins(logit_result, over="grp")]
    by_within = [float(row.estimate) for row in ws.margins(logit_result, within="grp")]
    np.testing.assert_allclose(by_within, by_over, rtol=1e-12)


def test_the_nested_form_gives_more_groups_than_either_variable_alone(logit_result) -> None:
    """A guard: `within(["grp","sub"])` must group by the JOINT values, not by the first alone."""

    nested = ws.margins(logit_result, within=["grp", "sub"])
    single = ws.margins(logit_result, within="grp")
    assert len(nested) == 8
    assert len(single) == 4
    assert len(nested) > len(single)


def test_a_within_variable_must_be_a_model_covariate(logit_result) -> None:
    """Measured: Stata raises `r(111) factor ... not found in list of covariates`."""

    frame = _frame()
    frame["outside"] = frame["grp"] * 2.0
    result = ws.Logit.from_formula("y ~ x + C(grp) + C(sub)", frame).fit()
    with pytest.raises(ConsistencyError, match="not a covariate|not in the model data"):
        ws.margins(result, within="outside")


def test_within_composes_with_the_other_options(logit_result) -> None:
    """`dydx` under a nested design must also work -- within only changes the grouping."""

    rows = ws.margins(logit_result, dydx="x", within=["grp", "sub"])
    assert len(rows) == 8
    for row in rows:
        assert np.isfinite(float(row.estimate))


def test_the_reference_level_of_a_nested_factor_is_grouped_too(logit_result) -> None:
    """Eight groups for 4 x 2 observations includes the reference levels; none may be dropped."""

    rows = ws.margins(logit_result, within=["grp", "sub"])
    assert all(np.isfinite(float(row.estimate)) for row in rows)
    assert len({row.label for row in rows}) == len(rows)
