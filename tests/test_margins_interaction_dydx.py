"""``margins, dydx(x)`` must differentiate THROUGH interaction columns.

Rounds 192 and 193 recorded this as a difference and then as a reverted attempt. ``margin, dydx(x)`` on a model with
``x`` interacted with ``z`` reported .6107388 -- exactly ``b_x`` -- because the derivative of the fitted index ignored
the interaction column.

MEASURED on StataNow 19.5 (200 rows, coefficients x .61073877, z .81421071, x:z .20754816, mean(z) .525):

    Stata `regress y c.x##i.z` then `margins, dydx(x)`   .7197016  .0688699  10.45  [.5838804, .8555227]
    Stata `regress y x z xz` then `margins, dydx(x)`     .6107388  (it cannot tell xz is a product)
    ours before this change                             .6107388  .1050608

The correct derivative is d eta_i / d x = b_x + b_xz * z_i, so the average marginal effect is b_x + b_xz * mean(z) and
the gradient's interaction slot holds mean_i(first_i * z_i) -- NOT mean(first) * mean(z), because the two pieces do not
separate. Numeric differentiation pinned the gradient at exactly [0, 1, 0, .525], and g' V g then gives .06886988.

TWO APPROACHES FAILED FIRST and are recorded so they are not retried:

* a STRUCTURAL test for interaction columns ("is this column x_position times another column?") also matched a
  continuous regressor against a constant and produced 2.08;
* using the raw design matrix in the gradient got the point estimate exactly right while leaving the standard error at
  the no-interaction value -- a failure mode that looks like success on the output line above it.

Interactions are therefore matched BY PARAMETER NAME (`x:z`, `x#z`, `x*z`).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "estimate": 0.7197016,
    "std_err": 0.0688699,
    "statistic": 10.45,
    "lower": 0.5838804,
    "upper": 0.8555227,
}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = (rng.random(n) < 0.5).astype(float)
    y = 1.0 + 0.5 * x + 0.8 * z + 0.3 * x * z + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z})


def _row(model: str = "y ~ x*z", **kwargs):
    fitted = ws.Regress.from_formula(model, _frame()).fit()
    results = ws.margins(fitted, dydx="x", **kwargs)
    return results


def test_the_interaction_model_reports_the_derivative_through_the_product() -> None:
    """MEASURED: .7197016, which is b_x + b_xz * mean(z) = .61073877 + .20754816 * .525."""

    assert float(_row().estimate) == pytest.approx(STATA["estimate"], abs=1e-7)


def test_the_probability_scale_value_is_not_just_the_own_coefficient() -> None:
    """THE OLD WRONG ANSWER was exactly b_x. Asserting the difference keeps it from returning silently."""

    assert abs(float(_row().estimate) - 0.61073877) > 1e-4


def test_the_standard_error_matches_stata() -> None:
    """This was .1050608 -- the no-interaction variance -- while the point estimate was already right."""

    assert float(_row().std_err) == pytest.approx(STATA["std_err"], abs=1e-7)


def test_the_interval_matches_stata() -> None:
    row = _row()
    assert float(row.ci_lower) == pytest.approx(STATA["lower"], abs=1e-6)
    assert float(row.ci_upper) == pytest.approx(STATA["upper"], abs=1e-6)


def test_the_t_statistic_matches_stata() -> None:
    assert float(_row().statistic) == pytest.approx(STATA["statistic"], abs=0.01)


def test_a_plain_model_is_unchanged() -> None:
    """No interaction means the derivative is the own coefficient and the standard error is the coefficient's own,
    which the module docstring records as a long-standing verified property."""

    row = _row("y ~ x + z")
    assert np.isfinite(float(row.estimate))
    assert np.isfinite(float(row.std_err))
    # b_x is unchanged by adding an unrelated z; the marginal effect equals it exactly in a linear model.
    fitted = ws.Regress.from_formula("y ~ x + z", _frame()).fit()
    names = [str(entry) for entry in fitted.param_names]
    coefficient = float(np.asarray(fitted.params, dtype=float)[names.index("x")])
    assert float(row.estimate) == pytest.approx(coefficient, abs=1e-9)


def test_a_continuous_interaction_also_passes_through() -> None:
    """The name-based walk is not restricted to a 0/1 factor; a product of two continuous columns must work too."""

    rng = np.random.default_rng(6001)
    n = 250
    a = rng.normal(size=n)
    b = rng.normal(size=n)
    y = 1.0 + 0.4 * a + 0.3 * b + 0.5 * a * b + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "a": a, "b": b})
    fitted = ws.Regress.from_formula("y ~ a*b", frame).fit()
    row = ws.margins(fitted, dydx="a")
    names = [str(entry) for entry in fitted.param_names]
    params = np.asarray(fitted.params, dtype=float)
    expected = float(params[names.index("a")]) + float(params[names.index("a:b")]) * float(
        b.mean()
    )
    assert float(row.estimate) == pytest.approx(expected, abs=1e-8)


def test_dydx_of_the_other_factor_symmetrically() -> None:
    """`z`'s marginal effect must pass through the same product from its own side."""

    fitted = ws.Regress.from_formula("y ~ x*z", _frame()).fit()
    row = ws.margins(fitted, dydx="z")
    names = [str(entry) for entry in fitted.param_names]
    params = np.asarray(fitted.params, dtype=float)
    expected = float(params[names.index("z")]) + float(
        params[names.index("x:z")]
    ) * float(_frame()["x"].mean())
    assert float(row.estimate) == pytest.approx(expected, abs=1e-8)
