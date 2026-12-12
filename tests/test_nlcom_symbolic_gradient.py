"""``nlcom``/``testnl`` differentiate the expression EXACTLY -- and ``**`` has no branch bug.

THE DEFECT THIS FILE PINS. ``nonlinear._gradient`` used a central difference with step
``1e-6 * max(1, |b_j|)``.  For a coefficient of size ~0.0066 (``weight`` in auto.dta) that
floor is a 150x larger *relative* perturbation than for a coefficient of size ~41, so the
truncation error of the difference grew with the same factor. MEASURED against the analytic
delta method (``regress mpg weight foreign`` then ``nlcom _b[weight]/_b[foreign]``):

    numeric gradient   : SE 2.0e-06 relative from analytic (5-6 correct digits)
    symbolic gradient  : SE exactly the analytic value (0.0e+00)

and against live StataNow 19.5, whose OWN value sits 2.0e-06 from the analytic delta method
-- so the "1.34e-05 difference" once recorded for this entry was Stata's rounding to the
second-order term, not a westata error.

THE ``**`` TRAP.  When only the EXPONENT varies, the derivative is ``u**v * ln(u) * v'``;
when only the BASE varies it is ``v * u**(v-1) * u'``.  Checking ``u > 0`` before checking
"is the exponent constant" raises (or silently takes the wrong branch) for a negative base
with an integral exponent, where ``g`` is perfectly differentiable: ``(-2)**3``.  The
constant-exponent case must be decided FIRST, before any ``ln``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.postestimation.nonlinear import _Expression

AUTO = "tests/data/auto.dta"


def _gradient(expression: str, names, point) -> np.ndarray:
    return _Expression(expression, names).derivative(np.asarray(point, dtype=float))


def test_ratio_derivative_is_exact():
    """The Stata ratio case, with a coefficient six orders of magnitude below 1."""

    weight, foreign = -0.006587886, -1.65002911
    gradient = _gradient("_b[weight] / _b[foreign]", ["weight", "foreign"],
                         [weight, foreign])
    expected = np.array([1.0 / foreign, -weight / foreign**2])
    assert gradient == pytest.approx(expected, rel=1e-15)


def test_the_big_step_floor_the_old_numeric_gradient_used_is_gone():
    """A coefficient near zero must not be perturbed by a fixed 1e-6."""

    gradient = _gradient("_b[x1]**2", ["x1"], [1e-6])
    # d/dx1 (x1^2) = 2*x1 = 2e-6.  A central difference with h = 1e-6 gets ~5 digits here
    # because the two function values differ in their 12th digit; the exact rule is exact.
    assert gradient[0] == pytest.approx(2e-6, rel=1e-13)


def test_constant_exponent_with_a_negative_base_is_differentiable():
    """``(-2)**3`` has derivative 12; testing ``u > 0`` first would raise instead."""

    assert _gradient("_b[x1]**3", ["x1"], [-2.0])[0] == pytest.approx(12.0, rel=1e-15)
    assert _gradient("_b[x1]**2", ["x1"], [-3.0])[0] == pytest.approx(-6.0, rel=1e-15)


def test_constant_base_does_not_take_the_logarithm_twice():
    """``d/dv 2**v = 2**v ln 2`` -- ``_apply_function`` applies ``log`` to its argument."""

    value = _gradient("2**_b[x1]", ["x1"], [3.0])[0]
    assert value == pytest.approx(8.0 * np.log(2.0), rel=1e-15)


def test_both_sides_varying():
    """``d/dx1`` and ``d/dx2`` of ``(_b[x2]+0.5)**_b[x1]`` at (2, 1.5), u = 2, v = 2."""

    gradient = _gradient("(_b[x2]+0.5)**_b[x1]", ["x1", "x2"], [2.0, 1.5])
    assert gradient[0] == pytest.approx(4.0 * np.log(2.0), rel=1e-15)   # v' direction
    assert gradient[1] == pytest.approx(4.0, rel=1e-15)                 # u' direction


@pytest.mark.parametrize(
    "expression, names, point, expected",
    [
        ("exp(_b[x1])", ["x1"], [0.5], [np.exp(0.5)]),
        ("log(_b[x1])", ["x1"], [2.0], [0.5]),
        ("sqrt(_b[x1])", ["x1"], [4.0], [0.25]),
        ("sin(_b[x1])", ["x1"], [0.3], [np.cos(0.3)]),
        ("cos(_b[x1])", ["x1"], [0.3], [-np.sin(0.3)]),
        ("logit(_b[x1])", ["x1"], [0.3], [1 / (0.3 * 0.7)]),
        ("exp(_b[x1]) / _b[x2]", ["x1", "x2"], [0.5, 2.0],
         [np.exp(0.5) / 2, -np.exp(0.5) / 4]),
        ("2*_b[x1] - 3*_b[x2]", ["x1", "x2"], [1.0, 1.0], [2, -3]),
        ("sqrt(_b[x1]**2)", ["x1"], [3.0], [1.0]),
    ],
)
def test_every_rule_matches_the_closed_form(expression, names, point, expected):
    assert _gradient(expression, names, point) == pytest.approx(
        np.asarray(expected, dtype=float), rel=1e-14
    )


def test_invlogit_rule():
    point = 0.3
    value = 1.0 / (1.0 + np.exp(-point))
    assert _gradient("invlogit(_b[x1])", ["x1"], [point])[0] == pytest.approx(
        value * (1.0 - value), rel=1e-14
    )


def test_nlcom_standard_error_is_the_analytic_delta_method():
    """The end-to-end claim: the fixed model reproduces the analytic SE exactly."""

    import westata as ws

    frame = pd.read_stata(AUTO, convert_categoricals=False)
    for column in ("mpg", "weight", "foreign"):
        frame[column] = frame[column].astype(float)
    fit = ws.Regress.from_formula("mpg ~ weight + foreign", frame).fit()
    result = fit.nlcom("_b[weight]/_b[foreign]")

    names = list(fit.param_names)
    params = np.asarray(fit.params, dtype=float)
    covariance = np.asarray(fit.cov_params(), dtype=float)
    i, j = names.index("weight"), names.index("foreign")
    gradient = np.array([1.0 / params[j], -params[i] / params[j] ** 2])
    analytic = float(np.sqrt(gradient @ covariance[np.ix_([i, j], [i, j])] @ gradient))

    # The old numeric gradient was 2.0e-06 away; exactness here means < 1e-14.
    assert result.std_err == pytest.approx(analytic, rel=1e-14)


def test_division_by_zero_still_reports_the_expression_error():
    from westata.postestimation.nonlinear import DivisionByZero

    expression = _Expression("_b[x1] / _b[x2]", ["x1", "x2"])
    with pytest.raises(DivisionByZero):
        expression.derivative(np.array([1.0, 0.0]))
