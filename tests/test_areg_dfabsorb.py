"""``areg ..., dfabsorb``: add back the degrees of freedom lost to collinearity among absorbed variables.

``areg.sthlp:151-154``::

    dfabsorb adjusts the degrees of freedom to account for collinearity among the absorbed variables.
    The default degrees of freedom assumes all absorbed variables are independent.  This option is
    ignored if only one absorbed variable is specified in absorb().

MEASURED on StataNow 19.5 (30 groups x 10 periods, the second absorb nested in the first)::

    areg y x, absorb(g c)             df_r 265   se 0.0300555306
    areg y x, absorb(g c) dfabsorb    df_r 269   se 0.0298312325

Both now match to every printed digit. The adjustment is 4, and there are two things to get right:

* the DOF count is ``sum(rank(each)) - rank(combined) - (k_absorb - 1)``. The raw difference is 5, one
  too many, because each indicator block carries its own constant and only one survives combining them.
* the standard errors must move with it. PyFixest's sandwich carries ``N/(N-K)``, so raising the
  denominator shrinks the SE by ``sqrt(df_default / df_dfabsorb)`` -- verified to 1e-9 against Stata's
  ratio 0.9925372104 against sqrt(265/269) 0.9925372091.

Reporting the new ``df_r`` while leaving the covariance untouched would publish an internally
inconsistent result, which is why both are asserted here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_DEFAULT = (265.0, 0.0300555306)
STATA_DFABSORB = (269.0, 0.0298312325)


def _frame(seed: int = 8801) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups, periods = 30, 10
    group = np.repeat(np.arange(groups), periods)
    time = np.tile(np.arange(1, periods + 1), groups)
    # `nested` is a coarsening of `group`, so absorbing both is collinear.
    nested = group % 5
    x = rng.normal(size=group.size)
    y = (
        1.0 + 0.5 * group / 10 + 0.3 * nested + 0.8 * x + rng.normal(size=group.size) * 0.5
    )
    return pd.DataFrame({"y": y, "g": group, "t": time, "c": nested, "x": x})


def _se(result, name: str = "x") -> float:
    names = [str(n) for n in result.param_names]
    return float(np.sqrt(np.diag(np.asarray(result.cov_params())))[names.index(name)])


def test_the_default_matches_stata() -> None:
    frame = _frame()
    result = ws.Areg.from_formula("y ~ x", frame, absorb=["g", "c"]).fit()
    assert float(result.e["df_r"]) == pytest.approx(STATA_DEFAULT[0])
    assert _se(result) == pytest.approx(STATA_DEFAULT[1], rel=1e-9)


def test_dfabsorb_matches_stata() -> None:
    frame = _frame()
    result = ws.Areg.from_formula(
        "y ~ x", frame, absorb=["g", "c"], dfabsorb=True
    ).fit()
    assert float(result.e["df_r"]) == pytest.approx(STATA_DFABSORB[0])
    assert _se(result) == pytest.approx(STATA_DFABSORB[1], rel=1e-9)


def test_dfabsorb_actually_changes_the_degrees_of_freedom() -> None:
    """A guard: if the flag were parsed and dropped the two would coincide."""

    frame = _frame()
    plain = ws.Areg.from_formula("y ~ x", frame, absorb=["g", "c"]).fit()
    adjusted = ws.Areg.from_formula(
        "y ~ x", frame, absorb=["g", "c"], dfabsorb=True
    ).fit()
    assert float(adjusted.e["df_r"]) > float(plain.e["df_r"])


def test_the_covariance_moves_with_the_degrees_of_freedom() -> None:
    """THE CONSISTENCY ASSERTION. `se` must shrink by sqrt(df_default / df_dfabsorb).

    Publishing the new df_r with the old covariance would be internally inconsistent and would look
    entirely normal in a table.
    """

    frame = _frame()
    plain = ws.Areg.from_formula("y ~ x", frame, absorb=["g", "c"]).fit()
    adjusted = ws.Areg.from_formula(
        "y ~ x", frame, absorb=["g", "c"], dfabsorb=True
    ).fit()
    ratio = _se(adjusted) / _se(plain)
    expected = np.sqrt(float(plain.e["df_r"]) / float(adjusted.e["df_r"]))
    assert ratio == pytest.approx(float(expected), rel=1e-10)


def test_dfabsorb_is_ignored_with_a_single_absorbed_variable() -> None:
    """``areg.sthlp:153-154``: "This option is ignored if only one absorbed variable is specified"."""

    frame = _frame()
    plain = ws.Areg.from_formula("y ~ x", frame, absorb="g").fit()
    flagged = ws.Areg.from_formula("y ~ x", frame, absorb="g", dfabsorb=True).fit()
    assert float(flagged.e["df_r"]) == pytest.approx(float(plain.e["df_r"]))
    assert _se(flagged) == pytest.approx(_se(plain), rel=1e-14)


def test_independent_absorbs_leave_nothing_to_add_back() -> None:
    """When the absorbed variables are independent the collinear count is zero, so `dfabsorb` is a
    no-op -- the option corrects OVERLAP, and there is none here."""

    frame = _frame()
    plain = ws.Areg.from_formula("y ~ x", frame, absorb=["g", "t"]).fit()
    flagged = ws.Areg.from_formula("y ~ x", frame, absorb=["g", "t"], dfabsorb=True).fit()
    assert float(flagged.e["df_r"]) == pytest.approx(float(plain.e["df_r"]))
