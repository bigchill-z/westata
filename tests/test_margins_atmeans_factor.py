"""``margins, atmeans`` with FACTOR variables: it used to raise, now it evaluates at the means.

``margins.sthlp:357-370`` describes ``asbalanced`` as shorthand for ``at((asbalanced) _factor)``, and
notes that combining it with ``atmeans`` yields the "adjusted treatment mean". The prerequisite for
any of that is that ``atmeans`` works AT ALL on a model containing a factor -- and it did not.

THE DEFECT: ``atmeans`` builds a dictionary of covariate means keyed by the coefficient NAME. For a
factor, the design columns are ``C(g)[T.2.0]``, ``C(g)[T.3.0]``, ... but the code keyed the entry by
the BASE factor name ``C(g)`` (via ``name.split("[")[0]``). ``_apply_at`` then looked for a column
called ``C(g)`` and raised

    at(): column 'C(g)' not in ['Intercept', 'C(g)[T.2.0]', 'C(g)[T.3.0]', 'x']

so ``margins, atmeans`` was UNUSABLE on any model with a factor -- not merely approximate.

THE FIX: key every entry by the actual design column name, so each indicator receives its own mean.
That is also what Stata does: for a balanced 3-level factor the two indicators average 1/3 each.

WHY THE AVERAGE AND MARGINAL EFFECTS MUST DIFFER: on a logit, the average marginal effect averages
``g'(x_i b)`` over observations while the marginal effect at the means evaluates ``g'`` once at the
covariate means. They agree only for a linear model, so a test asserting they differ is what proves
``atmeans`` is actually adjusting rather than silently doing nothing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 3301) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    g = rng.choice([1.0, 2.0, 3.0], size=n)
    index = -0.3 + 0.5 * x + np.where(g == 2, 0.4, np.where(g == 3, 0.9, 0.0))
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": g})


@pytest.fixture(scope="module")
def logit_result():
    return ws.Logit.from_formula("y ~ x + C(g)", _frame()).fit()


def test_atmeans_no_longer_raises_on_a_factor_model(logit_result) -> None:
    """THE REGRESSION TEST: this raised `KeyError: at(): column 'C(g)' not in [...]`."""

    row = ws.margins(logit_result, dydx="x", atmeans=True)
    assert np.isfinite(float(row.estimate))


def test_atmeans_keys_the_factor_columns_by_their_design_names(logit_result) -> None:
    """The mechanism: the reported `at_means` must name the INDICATOR columns, not the base factor."""

    row = ws.margins(logit_result, dydx="x", atmeans=True)
    recorded = {name: value for name, value, _ in row.at_means}
    assert "C(g)[T.2.0]" in recorded
    assert "C(g)[T.3.0]" in recorded
    # The base name must NOT appear -- that was the bug.
    assert "C(g)" not in recorded


def test_the_balanced_factor_means_are_one_over_the_level_count(logit_result) -> None:
    """Three equiprobable levels give each indicator a mean of 1/3 (the reference level is 0)."""

    recorded = {name: value for name, value, _ in ws.margins(logit_result, dydx="x", atmeans=True).at_means}
    assert float(recorded["C(g)[T.2.0]"]) == pytest.approx(1.0 / 3.0, abs=0.02)
    assert float(recorded["C(g)[T.3.0]"]) == pytest.approx(1.0 / 3.0, abs=0.02)


def test_the_continuous_covariate_is_at_its_sample_mean(logit_result) -> None:
    frame = _frame()
    recorded = {name: value for name, value, _ in ws.margins(logit_result, dydx="x", atmeans=True).at_means}
    assert float(recorded["x"]) == pytest.approx(float(frame["x"].mean()), rel=1e-10)


def test_the_marginal_effect_at_the_means_differs_from_the_average(logit_result) -> None:
    """A guard against `atmeans` silently doing nothing.

    For a NONLINEAR model these two are different numbers; if the option were dropped they would
    coincide and every test above would still pass.
    """

    average = float(ws.margins(logit_result, dydx="x").estimate)
    at_means = float(ws.margins(logit_result, dydx="x", atmeans=True).estimate)
    assert abs(average - at_means) > 1e-4


def test_atmeans_still_works_without_any_factor() -> None:
    """The fix must not disturb the case that already worked."""

    frame = _frame()
    result = ws.Logit.from_formula("y ~ x", frame).fit()
    row = ws.margins(result, dydx="x", atmeans=True)
    assert np.isfinite(float(row.estimate))
    recorded = {name: value for name, value, _ in row.at_means}
    assert float(recorded["x"]) == pytest.approx(float(frame["x"].mean()), rel=1e-10)


def test_atmeans_and_at_together_are_still_refused(logit_result) -> None:
    with pytest.raises(ValueError, match="atmeans"):
        ws.margins(logit_result, dydx="x", at={"x": 0.0}, atmeans=True)
