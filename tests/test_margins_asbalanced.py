"""``margins ..., asbalanced``: predictive margins over a balanced covariate distribution.

``margins.sthlp:357-370``: ``asbalanced`` behaves "as though there were an equal number of observations
in each level" of every factor, and is shorthand for ``at((asbalanced) _factor)``. Combined with
``atmeans`` it gives the "adjusted treatment mean".

VERIFIED against StataNow 19.5, standard errors aside::

    margins, at((asbalanced) g) predict(xb)   ->  0.24953299
    ours (predict_kind="xb", asbalanced=True) ->  0.24953301

with the coefficients ``_cons = -.28293307``, ``2.g = .4911108``, ``3.g = 1.1375868``, ``x = .3360379``
and ``mean(x) = -.03104748``. The balanced prediction

    (1/3)[(b0 + b_x*xbar) + (b0 + b2 + b_x*xbar) + (b0 + b3 + b_x*xbar)]

is 0.249533 -- so the balanced design is: every factor level counts equally, every continuous
covariate sits at its mean.

HOW THE FORMULA WAS FOUND: Stata's ``margins.ado`` is a wrapper that delegates to ``_marg_work.class``,
a COMPILED class with no readable source (the same situation as ``_GEEUC``). The formula was
reconstructed numerically from that single ``at((asbalanced) g)`` measurement rather than copied.

TWO MEASURED BEHAVIOURS WORTH PINNING:

* ``margins g, asbalanced`` equals ``margins g`` EXACTLY. Grouping by a factor already fixes that
  factor's distribution, so there is nothing left to balance -- not a bug, and Stata agrees.
* ``asbalanced`` together with ``dydx()`` is REFUSED here. Stata reports 0.08070425 where a balanced
  design gives 0.07869194, so Stata is not simply averaging the derivative over the balanced design.
  Refusing beats publishing a number that is visibly wrong.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA_BALANCED_XB = 0.24953299


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    g = rng.choice([1.0, 2.0, 3.0], size=n, p=[0.6, 0.3, 0.1])
    index = -0.3 + 0.5 * x + np.where(g == 2, 0.4, np.where(g == 3, 0.9, 0.0))
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-index))).astype(float)
    return pd.DataFrame({"y": y, "x": x, "g": g})


@pytest.fixture(scope="module")
def logit_result():
    return ws.Logit.from_formula("y ~ x + C(g)", _frame()).fit()


def test_the_balanced_prediction_matches_stata(logit_result) -> None:
    row = ws.margins(logit_result, predict_kind="xb", asbalanced=True)
    # rel=1e-6: Stata prints 8 significant digits, so the literal carries ~1e-7 of its own rounding.
    assert float(row.estimate) == pytest.approx(STATA_BALANCED_XB, rel=1e-6)


def test_balancing_actually_changes_the_prediction(logit_result) -> None:
    """A guard: if `asbalanced` were parsed and dropped these would coincide."""

    observed = float(ws.margins(logit_result, predict_kind="xb").estimate)
    balanced = float(ws.margins(logit_result, predict_kind="xb", asbalanced=True).estimate)
    assert abs(observed - balanced) > 1e-3


def test_grouping_by_the_factor_is_unaffected(logit_result) -> None:
    """`margins g, asbalanced` == `margins g`, measured; grouping already fixes the distribution."""

    plain = [float(row.estimate) for row in ws.margins(logit_result, over="g")]
    balanced = [
        float(row.estimate) for row in ws.margins(logit_result, over="g", asbalanced=True)
    ]
    np.testing.assert_allclose(balanced, plain, rtol=1e-12)


def test_the_balanced_design_has_one_row_per_level_combination(logit_result) -> None:
    """The mechanism: three levels of one factor give three balanced rows, not 300 observed ones."""

    from westata.postestimation.margins import _asbalanced_design

    frame = _frame()
    stored = logit_result.design_matrix
    design, names = stored[0], list(stored[1])
    balanced = _asbalanced_design(design, names)
    assert balanced.shape[0] == 3
    # Each indicator column is on exactly once, so the levels are represented equally.
    for name in names:
        if "[" in name:
            column = balanced[:, names.index(name)]
            assert float(column.sum()) == pytest.approx(1.0)
    # The continuous covariate sits at its sample mean in every balanced row.
    continuous = balanced[:, names.index("x")]
    assert float(continuous[0]) == pytest.approx(float(frame["x"].mean()), rel=1e-10)


def test_a_model_without_factors_balances_to_a_single_row() -> None:
    """With no factor there is nothing to balance, so the design collapses to the mean vector."""

    from westata.postestimation.margins import _asbalanced_design

    logit = ws.Logit.from_formula("y ~ x", _frame()).fit()
    design, names = logit.design_matrix[0], list(logit.design_matrix[1])
    balanced = _asbalanced_design(design, names)
    assert balanced.shape == (1, design.shape[1])


@pytest.mark.parametrize("form", ["dydx", "eyex", "dyex", "eydx"])
def test_asbalanced_works_with_every_marginal_effect_form(logit_result, form) -> None:
    """These used to be REFUSED because the balanced-design derivative did not reproduce Stata.

    The construction is now identified: `asbalanced` replaces each row's FACTOR dummies by their
    balanced value and keeps the continuous covariate at its own value. The balanced DESIGN, which
    also pins x at its mean, was the wrong object -- that is what the old refusal was reacting to.
    """

    plain = float(ws.margins(logit_result, **{form: "x"}).estimate)
    balanced = float(
        ws.margins(logit_result, **{form: "x"}, asbalanced=True).estimate
    )
    assert np.isfinite(balanced)
    # The option must DO something -- otherwise the test would pass on a no-op.
    assert balanced != pytest.approx(plain, rel=1e-6)
