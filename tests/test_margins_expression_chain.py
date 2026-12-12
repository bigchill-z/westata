"""``margins, dydx(...) expression(...)`` applies the chain -- measured, not inferred.

THE DEFECT THIS FILE PINS. ``margins()`` parsed ``expression()`` only inside the
predictive-margin branch and forwarded it to nothing else, so a marginal effect ignored
it completely: the row came back with the plain AME (``-.0004569``) under the heading
``Expression: Pr(foreign), predict()``, i.e. a silently wrong number, not a missing
option. MEASURED on StataNow 19.5 after ``logit foreign weight mpg`` (auto.dta):

    margins, dydx(weight)                             -.0004569  .0000571
    margins, dydx(weight) expression(exp(predict()))  -.0007385  .0001033

The second row is the chain applied per observation: Stata computes
``T'(p_i) * p_i(1-p_i) * b_w`` and averages. Its standard error therefore runs through
``T''`` as well, which is why the analytic gradient needs the second-derivative table
(``_EXPRESSION_SECOND_DERIVATIVES``) and not just ``T'``.

The complex-step references below are independent of the formula under test: they
differentiate the statistic itself. ``h = 1e-8`` -- NOT the ``1e-30`` an earlier probe
used, which is below the exponent range of the imaginary part and returns pure rounding
noise (that mistake is what made a correct formula look wrong).
"""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

MARGINS = importlib.import_module("westata.postestimation.margins")

AUTO = "tests/data/auto.dta"

#: StataNow 19.5, ``logit foreign weight mpg`` then
#: ``margins, dydx(weight) expression(exp(predict()))``.
STATATA_CHAINED_ESTIMATE = -0.0007384657572959999
STATATA_CHAINED_STD_ERR = 0.00010330081853077524
#: The same call WITHOUT ``expression()``, for contrast.
STATA_PLAIN_ESTIMATE = -0.0004569448


@pytest.fixture(scope="module")
def logit():
    frame = pd.read_stata(AUTO, convert_categoricals=False)
    for column in ("mpg", "weight", "foreign"):
        frame[column] = frame[column].astype(float)
    return ws.Logit.from_formula("foreign ~ weight + mpg", frame).fit()


def test_the_chain_reaches_the_marginal_effect(logit):
    """The estimate is Stata's chained number, not the plain AME."""

    chained = ws.margins(logit, dydx="weight", expression="exp(predict())")
    plain = ws.margins(logit, dydx="weight")

    assert chained.estimate == pytest.approx(STATATA_CHAINED_ESTIMATE, rel=1e-7)
    # The bug's signature was these two being the SAME number.
    assert chained.estimate != pytest.approx(plain.estimate, rel=1e-6)
    assert plain.estimate == pytest.approx(STATA_PLAIN_ESTIMATE, rel=1e-5)


def test_the_chain_reaches_the_standard_error(logit):
    chained = ws.margins(logit, dydx="weight", expression="exp(predict())")
    assert chained.std_err == pytest.approx(STATATA_CHAINED_STD_ERR, rel=1e-5)


def test_the_heading_names_the_chain(logit):
    chained = ws.margins(logit, dydx="weight", expression="exp(predict())")
    plain = ws.margins(logit, dydx="weight")
    assert chained.expression == "exp(predict())"
    assert plain.expression == "Pr(foreign), predict()"
    assert "Expression: exp(predict())" in str(chained)


def _complex_gradient(result, chain, position):
    """``d(AME)/db`` of ``mean_i T(g(eta_i)) * g'(eta_i) * b_j``, by complex-step."""

    design, design_names = result.design_matrix
    exog = np.asarray(design, dtype=float)
    params = np.asarray(result.params, dtype=float)
    index = list(design_names).index(list(result.param_names)[position])

    def statistic(vector):
        eta = exog @ vector
        probability = 1.0 / (1.0 + np.exp(-eta))
        p = probability
        transformed = np.exp(p)
        # The average of a COMPLEX array keeps its imaginary part; ``float(np.mean(...))``
        # discarded it, which turned every reference entry into the real part (0 for a
        # symmetric perturbation) and then divided by zero.
        return np.mean(transformed * p * (1 - p) * vector[index])

    step = 1e-8
    out = np.zeros(params.size)
    for slot in range(params.size):
        delta = np.zeros(params.size, dtype=complex)
        delta[slot] = step * 1j
        out[slot] = np.imag(statistic(params.astype(complex) + delta)) / step
    return out


def test_the_analytic_gradient_matches_a_complex_step_derivative(logit):
    """The closed form equals a derivative of the statistic -- independent of the formula."""

    design, _names = logit.design_matrix
    exog = np.asarray(design, dtype=float)
    position = list(logit.param_names).index("weight")
    _estimate, gradient = MARGINS._analytic_chained_marginal_effect(
        logit, exog, "pr", position, chain=["exp"]
    )
    reference = _complex_gradient(logit, ["exp"], position)
    assert np.max(np.abs(gradient - reference) / np.abs(reference)) < 1e-9


def test_the_second_derivative_table_covers_every_transform():
    """An added transform must not ship with ``T``/``T'`` but no ``T''``."""

    assert set(MARGINS._EXPRESSION_FUNCTIONS) == set(
        MARGINS._EXPRESSION_SECOND_DERIVATIVES
    )


@pytest.mark.parametrize(
    "name, points",
    [
        ("exp", [0.3]),
        ("log", [2.0]),
        ("sqrt", [4.0]),
        ("square", [1.5]),
        ("invlogit", [0.4]),
    ],
)
def test_each_second_derivative_matches_a_finite_difference(name, points):
    """``T''`` checked against a central difference of ``T'`` itself.

    The step is 1e-4, not 1e-6: ``T'`` is only known to ~1e-16 relative, so a 1e-6 step
    makes the difference of two nearly equal numbers lose 8 digits (the invlogit case
    failed for exactly that reason, with the analytic value correct).
    """

    for point in points:
        step = 1e-4
        first_plus = MARGINS._expression_derivatives(name, np.asarray([point + step]))[1]
        first_minus = MARGINS._expression_derivatives(name, np.asarray([point - step]))[1]
        numeric = (first_plus - first_minus) / (2 * step)
        analytic = MARGINS._expression_second(name, np.asarray([point]))
        assert analytic == pytest.approx(float(numeric[0]), rel=1e-8)


def test_a_factor_with_no_analytic_family_does_not_raise(logit):
    """The numeric discrete-change path used to hit ``NameError: _adaptive_steps``."""

    frame = pd.read_stata(AUTO, convert_categoricals=False)
    for column in ("mpg", "weight", "foreign"):
        frame[column] = frame[column].astype(float)
    tobit = ws.Tobit.from_formula("mpg ~ weight + foreign", frame, lower=17).fit()
    row = ws.margins(tobit, dydx="foreign", predict_kind="e", factor_vars=["foreign"])
    assert np.isfinite(row.estimate) and np.isfinite(row.std_err)
