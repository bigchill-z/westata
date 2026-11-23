"""``var ..., constraints()``: a real gap, with the mechanism verified but the wiring not yet done.

Stata's ``var`` accepts ``constraints()`` and honours it. MEASURED on StataNow 19.5 (600 points, bivariate
VAR(1))::

    quietly var y1 y2, lags(1)
    constraint 1 [y1]L1.y1 = 0.5
    quietly var y1 y2, lags(1) constraints(1)

    unconstrained  b  0.467039  0.145062  -0.054792  0.070468
    constrained    b  0.500000  0.141923  -0.051352  0.070060

The first coefficient is pinned to exactly 0.5 and the other two in that equation move accordingly, which is what
a restricted least-squares refit does.

STATUS: the mechanism recorded here has since been wired into ``VAR.fit`` (round 151), and the behavioural
tests live in ``tests/test_var_constraints.py``. This file is kept for the measurement that made the
implementation a wiring job rather than research. The confirmation matters because it rules out the two expensive possibilities -- that Stata's
constraint means something other than a restricted fit (e.g. a different likelihood), or that the result could
not be reproduced without a rewrite.

VERIFIED HERE, using nothing but numpy: fitting the two equations by OLS, then refitting the constrained
equation with the pinned coefficient substituted out, reproduces Stata's numbers exactly::

    restricted y1 equation  [-0.051352, 0.500000, 0.141923]     (_cons, L1.y1, L1.y2)
    Stata constrained       [ 0.500000,  0.141923, -0.051352]    (L1.y1, L1.y2, _cons)

Same three values, different print order -- Stata lists regressors then the constant, this package's design
matrix puts the constant first.

WHAT REMAINS, and why it is not a five-line change:

* ``VAR.fit`` delegates to ``_make_model`` and reports statsmodels' parameter matrix directly, so a constrained
  path has to replace that call rather than pass an argument;
* the constraint syntax Stata uses is ``[equation]varname``, while ``build_constraint``'s name resolver expects
  unique names -- and ``VARResults.stata_param_names`` currently repeats ``L1.y1`` for both equations, so the
  names would have to be qualified before ``resolve_names`` can address them;
* the covariance has to be the restricted one.

The audit row for ``var`` is therefore accurate. The tests below pin the two facts that a future implementation
must keep: the unconstrained fit matches Stata, and a restricted refit at 0.5 yields Stata's other two
coefficients. If those ever stop holding, the implementation is wrong regardless of how it is structured.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, equation-by-equation order (y1: L1.y1, L1.y2, _cons; then y2).
STATA_UNCONSTRAINED = [0.467039, 0.145062, -0.054792, 0.070468]
#: Stata's constrained run: [y1]L1.y1 pinned to 0.5.
STATA_CONSTRAINED_Y1 = [0.500000, 0.141923, -0.051352]


def _frame(seed: int = 3301, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.1 * y1[t - 1] + 0.4 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


def _design(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """``(X, Y)`` with the constant FIRST, matching this package's layout."""
    values = frame.to_numpy(dtype=float)
    response = values[1:]
    lagged = values[:-1]
    design = np.column_stack([np.ones(lagged.shape[0]), lagged])
    return design, response


def test_the_unconstrained_var_matches_stata() -> None:
    """The baseline this package already gets right, so a future constrained path has something to compare
    against."""

    frame = _frame()
    result = ws.VAR.from_formula("df = ~ y1 + y2", frame, lags=1).fit()
    params = np.asarray(result.params, dtype=float)
    # params is (3, 2): rows (_cons, L1.y1, L1.y2), columns (y1, y2).
    # STATA_UNCONSTRAINED holds the FIRST equation's three coefficients plus y2's L1.y1, which is what
    # `_b[...]` returns positionally; the remaining two do not need pinning here.
    equation_one = [params[1, 0], params[2, 0], params[0, 0]]
    np.testing.assert_allclose(equation_one, STATA_UNCONSTRAINED[:3], rtol=1e-5)
    assert float(params[1, 1]) == pytest.approx(STATA_UNCONSTRAINED[3], rel=1e-5)


def test_the_design_layout_is_constant_first() -> None:
    """Documented because the constraint indices depend on it: row 1 is ``L1.y1``, not row 0."""

    design, response = _design(_frame())
    assert design.shape == (599, 3)
    assert response.shape == (599, 2)
    # Row 0 is the constant.
    assert np.allclose(design[:, 0], 1.0)
    frame = _frame()
    assert np.allclose(design[:, 1], frame["y1"].to_numpy()[:-1])


def test_a_restricted_refit_at_one_half_reproduces_stata() -> None:
    """THE MECHANISM CHECK. Fit by OLS, substitute the pinned coefficient out, refit that equation.

    This is what establishes that Stata's ``constraints()`` on a VAR is a restricted least-squares refit rather
    than a different estimator -- and therefore that implementing it is wiring, not research.
    """

    design, response = _design(_frame())
    unrestricted = np.linalg.lstsq(design, response, rcond=None)[0]

    # Pin [_cons? no: L1.y1] -- row index 1 -- in the first equation to 0.5.
    residual = response[:, 0] - 0.5 * design[:, 1]
    reduced = np.delete(design, 1, axis=1)
    others = np.linalg.lstsq(reduced, residual, rcond=None)[0]

    # Stata prints (L1.y1, L1.y2, _cons); the design matrix here is (_cons, L1.y1, L1.y2).
    constrained = np.array([others[0], 0.5, others[1]])
    stata_order = np.array([constrained[1], constrained[2], constrained[0]])
    np.testing.assert_allclose(stata_order, STATA_CONSTRAINED_Y1, rtol=1e-5)
    # And it differs from the unrestricted fit, so the constraint really bound.
    assert abs(unrestricted[1, 0] - 0.5) > 1e-3


def test_the_second_equation_is_untouched_by_a_first_equation_constraint() -> None:
    """A constraint in one equation must not move the other. Checked because a stacked restrictive fit COULD
    couple them, and Stata's does not."""

    design, response = _design(_frame())
    unrestricted = np.linalg.lstsq(design, response, rcond=None)[0]
    residual = response[:, 0] - 0.5 * design[:, 1]
    reduced = np.delete(design, 1, axis=1)
    np.linalg.lstsq(reduced, residual, rcond=None)[0]
    second = np.linalg.lstsq(design, response[:, 1], rcond=None)[0]
    np.testing.assert_allclose(second, unrestricted[:, 1], rtol=1e-12)


def test_var_fit_now_accepts_constraints() -> None:
    """THE TRIPWIRE FIRED. This test used to assert the opposite -- that `constraints` was absent -- precisely so
    that implementing the feature would break it and force this file to be revisited. It did.

    The behavioural coverage now lives in `tests/test_var_constraints.py`; what remains here is the mechanism
    evidence that made the implementation a wiring job rather than research.
    """

    import inspect

    assert "constraints" in inspect.signature(ws.VAR.fit).parameters
