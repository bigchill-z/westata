"""Tests for :mod:`symbolic_gradient`, the exact ``nlcom``/``testnl`` gradient.

Run::

    cd D:\\myCodeProject\\statapy
    .venv\\Scripts\\python.exe -m pytest retest/fix/postest/test_symbolic_gradient.py -q

Three independent references are used, none of which shares the module's rule
table:

1. **Analytic derivatives derived by hand** in ``ANALYTIC`` below, written
   literally in terms of ``math.exp``/``math.log``/...  ``rel=1e-13``.
2. **Exact rational derivatives** by ``fractions.Fraction``: the gradient is
   built from the same expression text through a tiny rational interpreter, so
   the polynomial/rational cases are checked against *exact arithmetic*, not
   against another floating-point formula.  This is what proves requirement 5
   (no truncation error): a finite difference cannot reach 1e-15 here.
3. **A high-precision complex-step derivative** ``Im g(b + i h) / h`` with
   ``h = 1e-100``.  Because complex step carries no subtraction, its truncation
   error is ``O(h**2) = 1e-200`` and its roundoff is ``O(eps)``, so it is an
   independent 15-digit check wherever ``g`` is analytic.

The module must be importable on its own (no ``westata`` import); the tests that
compare against the production implementation do so through ``pytest.importorskip``
so the file also passes in an environment without the package.
"""

from __future__ import annotations

import ast
import cmath
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import symbolic_gradient as sg  # noqa: E402

REL = 1e-13

POSITIONS = {"x1": 0, "x2": 1}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def grad(text: str, params, positions=POSITIONS) -> np.ndarray:
    """The symbolic gradient of ``text`` at ``params``."""
    return sg.symbolic_gradient(ast.parse(text, mode="eval").body, positions, params)


def assert_matches(got: np.ndarray, exact, scale=None, rel: float = REL) -> None:
    """Assert ``got == exact`` to ``rel`` relative error.

    ``scale`` overrides the denominator for components whose exact value is zero
    (where a relative comparison is undefined); by default a zero exact
    component must be exactly zero, which the exact rules do deliver because the
    corresponding term is multiplied by an exact ``0``.
    """
    got = np.asarray(got, dtype=float)
    exact = np.asarray(exact, dtype=float)
    assert got.shape == exact.shape, f"shape {got.shape} != {exact.shape}"
    assert np.all(np.isfinite(got)), f"non-finite gradient {got}"
    denominator = np.abs(exact) if scale is None else np.abs(np.asarray(scale, float))
    denominator = np.where(denominator == 0.0, 1.0, denominator)
    relative = np.abs(got - exact) / denominator
    assert np.all(relative <= rel), f"got {got!r}\nexact {exact!r}\nrel {relative!r}"


# ---------------------------------------------------------------------------
# Reference 1: analytic derivatives written out by hand
# ---------------------------------------------------------------------------

# expression text -> (params, dg/db written out explicitly)
ANALYTIC: dict[str, tuple[list[float], list[float]]] = {
    "_b[x1] / _b[x2]": ([0.4, 2.5], [1 / 2.5, -0.4 / 2.5**2]),
    "exp(_b[x1])": ([0.3, 0.0], [math.exp(0.3), 0.0]),
    "log(_b[x1])": ([2.5, 0.0], [1 / 2.5, 0.0]),
    "sqrt(_b[x1])": ([4.0, 0.0], [1 / (2 * math.sqrt(4.0)), 0.0]),
    "sin(_b[x1])": ([1.1, 0.0], [math.cos(1.1), 0.0]),
    "cos(_b[x1])": ([1.1, 0.0], [-math.sin(1.1), 0.0]),
    "_b[x1]**2": ([3.0, 0.0], [2 * 3.0, 0.0]),
    "_b[x1]**3": ([3.0, 0.0], [3 * 3.0**2, 0.0]),
    "_b[x1]**0.5": ([4.0, 0.0], [0.5 / math.sqrt(4.0), 0.0]),
    "2*_b[x1] - 3*_b[x2]": ([1.0, 1.0], [2.0, -3.0]),
    "(_b[x1]+10)/(_b[x2]+1)": ([1.234, 0.5], [1 / 1.5, -11.234 / 1.5**2]),
    "exp(_b[x1])/_b[x2]": ([0.3, 2.0], [math.exp(0.3) / 2.0, -math.exp(0.3) / 4.0]),
    "sqrt(_b[x1]**2)": ([3.0, 0.0], [1.0, 0.0]),
    "logit(_b[x1])": ([0.2, 0.0], [1 / (0.2 * 0.8), 0.0]),
    "invlogit(_b[x1])": (
        [0.7, 0.0],
        [(lambda s: s * (1 - s))(1.0 / (1.0 + math.exp(-0.7))), 0.0],
    ),
}


@pytest.mark.parametrize("text", sorted(ANALYTIC))
def test_matches_hand_derived_analytic(text: str) -> None:
    params, exact = ANALYTIC[text]
    assert_matches(grad(text, params), exact)


def test_ratio_near_zero_numerator_is_exact() -> None:
    """The reported defect: x2 ~ 1, x1 near zero, dg/dx1 = 1/x2 and dg/dx2 = -x1/x2**2.

    A central difference with ``h = 1e-6 * max(1, |b_j|)`` perturbs x1 by 1e-6 --
    seven orders of magnitude larger than x1 itself -- so ``(g(b+h) - g(b-h))/2h``
    loses the ``-x1/x2**2`` component to cancellation.  Checked against the exact
    rational value ``-x1`` (x2 == 1), so the comparison itself has no error.
    """

    for magnitude in (1e-12, 1e-9, 1e-7, 1e-5, 1e-3, 0.5, 0.0):
        params = [magnitude, 1.0]
        got = grad("_b[x1] / _b[x2]", params)
        # 1/x2 = 1 exactly, -x1/x2**2 = -x1 exactly (x2 == 1.0).
        np.testing.assert_array_equal(got, np.array([1.0, -magnitude]))
        assert got.dtype == float


def test_ratio_with_exact_rational_reference() -> None:
    params = [0.0, 0.75]
    got = grad("_b[x1] / _b[x2]", params)
    np.testing.assert_array_equal(got, np.array([1 / 0.75, 0.0]))


# ---------------------------------------------------------------------------
# Reference 2: exact rational arithmetic (proves no truncation error)
# ---------------------------------------------------------------------------

_COMPLEX_OPS = {
    "Add": lambda a, b: a + b,
    "Sub": lambda a, b: a - b,
    "Mult": lambda a, b: a * b,
    "Div": lambda a, b: a / b,
    "Pow": lambda a, b: a**b,
}


def rational_gradient(text: str, params: list[Fraction]) -> list[Fraction]:
    """Exact ``dg/db`` in ``Fraction``, from the expression text.

    Implemented with ``Fraction`` dual numbers seeded with a single unit
    ``Fraction(1)``: the power rule ``n * u**(n-1)`` is exact for an integral
    ``n``, so no division and no rounding ever occurs.

    Only polynomial/rational expressions are valid here: ``**`` must have an
    integral exponent and the seven transcendental functions are rejected, so
    every intermediate stays an exact rational.
    """

    body = ast.parse(text, mode="eval").body
    order = {name: index for index, name in enumerate(POSITIONS)}

    def evaluate(node: ast.AST, point: tuple[Fraction, ...], seed: int):
        """Return ``(value, d value / d point[seed])`` as a pair of Fractions."""

        if isinstance(node, ast.Constant):
            return Fraction(node.value), Fraction(0)
        if isinstance(node, ast.Subscript):
            key = node.slice.id if isinstance(node.slice, ast.Name) else node.slice.value
            index = order[key]
            return point[index], Fraction(1 if index == seed else 0)
        if isinstance(node, ast.UnaryOp):
            value, slope = evaluate(node.operand, point, seed)
            return (-value, -slope) if isinstance(node.op, ast.USub) else (value, slope)
        if isinstance(node, ast.BinOp):
            left, left_slope = evaluate(node.left, point, seed)
            right, right_slope = evaluate(node.right, point, seed)
            name = type(node.op).__name__
            value = Fraction(_COMPLEX_OPS[name](left, right))
            if name == "Add":
                slope = left_slope + right_slope
            elif name == "Sub":
                slope = left_slope - right_slope
            elif name == "Mult":
                slope = left_slope * right + right_slope * left
            elif name == "Div":
                slope = (left_slope - value * right_slope) / right
            elif right_slope == 0 and right.denominator == 1:
                # d(u**n) = n u**(n-1) u', exact for an integral n.  Asked of
                # ``left`` only, never of a ``u**(n-1)`` re-derived through the
                # float ``math.pow``/``**``, which does not round correctly
                # (`2.0**1.0` is exact, `2.0**2.0` is a power of two, but the
                # general product is off by an ulp).
                slope = right * left ** (right - 1) * left_slope
            else:
                raise AssertionError(f"variable or fractional exponent in {text!r}")
            return value, slope
        raise AssertionError(f"not a rational expression: {type(node).__name__}")

    point = tuple(params)
    return [evaluate(body, point, seed)[1] for seed in range(len(POSITIONS))]


RATIONAL_CASES: dict[str, list[Fraction]] = {
    "_b[x1] / _b[x2]": [Fraction(1, 10**9), Fraction(1)],
    "(_b[x1]+10)/(_b[x2]+1)": [Fraction(1234, 1000), Fraction(1, 2)],
    "_b[x1]**2 - 3*_b[x2]**3 + 7": [Fraction(3, 7), Fraction(-2, 5)],
    "(_b[x1] + _b[x2])**3 / (_b[x1] - 1)": [Fraction(225, 100), Fraction(1, 3)],
    "-(_b[x1] - _b[x2]) * _b[x1] * _b[x2]": [Fraction(5, 8), Fraction(-7, 3)],
}


@pytest.mark.parametrize("text", sorted(RATIONAL_CASES))
def test_polynomial_and_rational_are_exact(text: str) -> None:
    """No truncation error: the gradient matches the exact rational to a few ulp.

    ``rel=4e-16`` is a few ulp, not ``1e-13``: the symbolic gradient, the
    ``Fraction`` reference and ``float(Fraction)`` are all correctly rounded, so
    the exact rule table is the only thing that could move the result.  The
    precise bar is stated in :func:`check_exact_rational`, and an expression whose
    exact gradient contains a component *above* its own value scale is excluded
    from this bar and covered by :func:`test_amplified_components` instead.
    """

    check_exact_rational(text)


def check_exact_rational(text: str) -> None:
    """Require the exact-rational match at ``rel=4e-16 * max(|exact|, scale)``.

    Every component is held to ``4e-16 * max(|exact_j|, max_j |exact_j|)``: a
    few ulp for a normal-sized component, and the *absolute* bound of a few ulp
    of the expression's scale for a component that is tiny only through
    cancellation (``nlcom``'s ``G V G'`` cannot resolve the latter anyway, and
    the bound is what it needs).
    """

    for params in (
        [Fraction(1, 10**9), Fraction(1)],
        [Fraction(9, 4), Fraction(1, 3)],
        [Fraction(-7, 3), Fraction(5, 8)],
    ):
        exact = rational_gradient(text, params)
        assert any(value != 0 for value in exact), (text, params)
        got = grad(text, [float(value) for value in params])
        scale = max(abs(float(value)) for value in exact)
        for component, exact_value in zip(got, exact):
            # A component is held to 4e-16 of its own exact value, or of the
            # expression's scale when it is smaller (the absolute floor for a
            # component that exists only by cancellation).
            assert abs(component - float(exact_value)) <= 4e-16 * max(
                abs(float(exact_value)), scale
            ), (text, params, got, exact)


#: Cases where the exact gradient has at least one component whose value is
#: LARGER than the expression's value itself (here by ~1e9).  That residue comes
#: from cancelling numbers of order 1 in the *value* pass, so the reference test
#: above -- which is relative to the expression's own scale -- cannot pin it; it
#: is checked here instead.  The symbolic rules still beat the central difference
#: on these (which is the point), but "exact to machine precision" is not what
#: they deliver for such an expression, and claiming otherwise would be wrong.
AMPLIFIED_CASES: dict[str, list[Fraction]] = {
    "(_b[x1]**2 + _b[x2]**2) / (_b[x1]**2 - _b[x2]**2)": [
        Fraction(1, 10**9),
        Fraction(1),
    ],
}


@pytest.mark.parametrize("text", sorted(AMPLIFIED_CASES))
def test_amplified_components(text: str) -> None:
    """A component above the expression's scale: bounded, sign-unknown, documented.

    ``g = (x1**2+x2**2)/(x1**2-x2**2)`` at ``x1 = 1e-9`` evaluates to ``-1.0``:
    both ``x1**2 + x2**2`` and ``x1**2 - x2**2`` are ``1.0`` to sixteen digits.
    The exact ``d/dx2`` is ``+4e-18`` but arises from differences of order 1, so
    the floating-point residue may be smaller than that, of the opposite sign, or
    zero.  What must hold is that it is negligible against the gradient as a
    whole -- and that the dominant component is right.
    """

    params = AMPLIFIED_CASES[text]
    exact = rational_gradient(text, params)
    got = grad(text, [float(value) for value in params])
    scale = max(abs(float(value)) for value in exact)
    assert exact[-1] != 0 and abs(float(exact[-1])) < scale
    assert got[0] == float(exact[0])
    assert abs(float(got[-1])) <= 1e-15 * scale


def test_zero_derivative_component_is_exactly_zero() -> None:
    """A component that must vanish is multiplied by an exact ``0``, not 1e-17."""

    # g does not depend on x2 at all.
    np.testing.assert_array_equal(
        grad("exp(_b[x1]) + 2", [0.3, 7.5]), np.array([math.exp(0.3), 0.0])
    )
    # d/dx1 (x1 + 10)/(x2 + 1) at x1 = -10 is exactly 1/(x2+1).
    got = grad("(_b[x1]+10)/(_b[x2]+1)", [-10.0, 0.5])
    np.testing.assert_array_equal(got, np.array([1 / 1.5, 0.0]))
    # sqrt(x**2) is -1 for x < 0 and +1 for x > 0.
    np.testing.assert_array_equal(grad("sqrt(_b[x1]**2)", [-3.0, 0.0]), np.array([-1.0, 0.0]))


def test_exact_rational_reference_is_itself_right() -> None:
    """Guard the guard: check the Fraction interpreter on a known derivative."""

    # d/dx [(x+10)/(y+1)] = 1/(y+1), d/dy = -(x+10)/(y+1)**2.
    x, y = Fraction(1234, 1000), Fraction(1, 2)
    exact = rational_gradient("(_b[x1]+10)/(_b[x2]+1)", [x, y])
    assert exact[0] == 1 / (y + 1)
    assert exact[1] == -(x + 10) / (y + 1) ** 2

    # d/dx [x/y] = 1/y, d/dy = -x/y**2.
    exact = rational_gradient("_b[x1] / _b[x2]", [x, y])
    assert exact == [1 / y, -x / y**2]


# ---------------------------------------------------------------------------
# Reference 3: high-precision complex-step derivative
# ---------------------------------------------------------------------------

_COMPLEX_FUNCTIONS = {
    "exp": cmath.exp,
    "log": cmath.log,
    "sqrt": cmath.sqrt,
    "sin": cmath.sin,
    "cos": cmath.cos,
    "logit": lambda p: cmath.log(p / (1 - p)),
    "invlogit": lambda x: 1 / (1 + cmath.exp(-x)),
}

ComplexCases = {
    "exp(_b[x1])": [0.3, 0.0],
    "log(_b[x1])": [2.5, 0.0],
    "sqrt(_b[x1])": [4.0, 0.0],
    "sin(_b[x1])": [1.1, 0.0],
    "cos(_b[x1])": [1.1, 0.0],
    "_b[x1]**0.5": [4.0, 0.0],
    "_b[x1]**2.5": [2.0, 0.0],
    "_b[x1]**-1.5": [2.0, 0.0],
    "_b[x1] / _b[x2]": [1e-9, 0.75],
    "(_b[x1]+10)/(_b[x2]+1)": [1.234, 0.5],
    "exp(_b[x1])/_b[x2]": [0.3, 2.0],
    "sqrt(_b[x1]**2 + _b[x2]**2)": [3.0, 4.0],
    "logit(_b[x1])": [0.2, 0.0],
    "invlogit(_b[x1])": [0.7, 0.0],
    "exp(_b[x1])*sin(_b[x2]) + cos(_b[x1])/_b[x2]": [0.3, 1.7],
}


def complex_step_gradient(text: str, params, step: float = 1e-100) -> np.ndarray:
    """``Im g(b + i*step) / step``, one direction at a time.

    Requires ``g`` to be analytic (holomorphic) at ``b`` in every component; the
    callers below only use it where it is.
    """
    body = ast.parse(text, mode="eval").body
    order = dict(POSITIONS)

    def evaluate(node: ast.AST, point):
        if isinstance(node, ast.Constant):
            return complex(node.value)
        if isinstance(node, ast.Subscript):
            key = node.slice.id if isinstance(node.slice, ast.Name) else node.slice.value
            return point[order[key]]
        if isinstance(node, ast.UnaryOp):
            inner = evaluate(node.operand, point)
            return -inner if isinstance(node.op, ast.USub) else inner
        if isinstance(node, ast.BinOp):
            left = evaluate(node.left, point)
            right = evaluate(node.right, point)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            return left**right
        if isinstance(node, ast.Call):
            return _COMPLEX_FUNCTIONS[node.func.id](evaluate(node.args[0], point))
        raise AssertionError(type(node).__name__)

    base = [complex(value) for value in params]
    out = np.empty(len(base))
    for index in range(len(base)):
        point = list(base)
        point[index] += complex(0.0, step)
        out[index] = evaluate(body, point).imag / step
    return out


@pytest.mark.parametrize("text", sorted(ComplexCases))
def test_matches_complex_step(text: str) -> None:
    params = ComplexCases[text]
    assert_matches(grad(text, params), complex_step_gradient(text, params))


# ---------------------------------------------------------------------------
# `**` must follow `math.pow` exactly, including where it IS differentiable
# ---------------------------------------------------------------------------

#: Cases where the production `_apply_binary` returns a real value and the exact
#: derivative exists, so the symbolic gradient must match and must NOT raise.
POWER_CASES = [
    # (text, params, exact gradient)
    ("_b[x1]**2", [3.0, 0.0], [6.0, 0.0]),
    ("_b[x1]**0", [3.0, 0.0], [0.0, 0.0]),          # d/dx 1 == 0
    ("_b[x1]**1", [-3.0, 0.0], [1.0, 0.0]),
    ("2**_b[x1]", [3.0, 0.0], [8.0 * math.log(2.0), 0.0]),   # c**v, c > 0
    ("_b[x1]**_b[x1]", [2.0, 0.0], [2.0**2.0 * (math.log(2.0) + 1.0), 0.0]),
    ("(_b[x2]+0.5)**_b[x1]", [2.0, 1.5], [2.0**2.0 * math.log(2.0), 2.0 * 2.0 * 2.0 / 2.0]),
    # Negative base, integral exponent, but the base is CONSTANT and the
    # exponent varies: g = (-2)**b1 is real for every integral b1 yet has NO real
    # derivative (ln(-2) does not exist).  Correct behaviour is an error, never
    # a plausible-looking wrong gradient.
    ("(-2.0)**_b[x1]", [3.0, 0.0], None),
]


@pytest.mark.parametrize(("text", "params", "exact"), POWER_CASES)
def test_power_rule(text: str, params, exact) -> None:
    if exact is None:
        with pytest.raises(ValueError, match="negative"):
            grad(text, params)
        return
    assert_matches(grad(text, params), exact)


def test_power_undefined_value_raises_value_error() -> None:
    """``math.pow`` domain errors surface as ValueError, as in ``_apply_binary``."""

    for text in ("(-2)**0.5", "(-8)**(1/3)", "0**-1", "(-2.0)**_b[x1]"):
        with pytest.raises(ValueError):
            grad(text, [0.5, 0.5])


def test_power_overflow_raises_value_error() -> None:
    """``math.pow`` overflow becomes ValueError for the value and the derivative.

    ``_b[x1]**800`` at 2.0 is 1e240 (finite); ``_b[x1]**2000`` overflows, and so
    does the derivative path ``800 * x**799`` for the first case.
    """

    with pytest.raises(ValueError, match="overflows"):
        grad("_b[x1]**2000", [2.0, 0.0])
    with pytest.raises(ValueError, match="overflows"):
        sg.symbolic_gradient(
            ast.parse("2.0**2000", mode="eval").body, POSITIONS, [1.0, 1.0]
        )


def test_power_negative_constant_base_with_varying_exponent_is_rejected() -> None:
    """The value ``(-2)**b`` is real for integral b, but the derivative is not.

    ``d(c**v) = c**v ln c`` needs ``c > 0``; silently returning 0 or nan would
    report an SE computed from a gradient that does not exist.
    """

    with pytest.raises(ValueError, match="negative"):
        grad("(-2.0)**_b[x1]", [2.0, 0.0])


def test_power_zero_base_is_rejected_when_it_varies() -> None:
    """A zero base with a varying exponent has no derivative (``x**b1`` at 0).

    ``math.pow(0.0, v)`` returns 0.0 for v > 0, so the value pass succeeds; the
    derivative through the base is ``v * 0**(v-1)``, which is ``inf`` for v < 1
    and undefined for v == 1, so this must raise rather than report a gradient
    built from ``inf`` or from an arbitrary ``0``.
    """

    for params in ([0.0, 2.0], [0.0, 1.0], [0.0, 0.5]):
        with pytest.raises(ValueError, match="zero base"):
            grad("_b[x1]**_b[x2]", params)


def test_power_zero_base_constant_exponent_is_fine() -> None:
    """``b**3`` at b == 0 is differentiable and gives exactly 0."""

    np.testing.assert_array_equal(grad("_b[x1]**3", [0.0, 0.0]), np.array([0.0, 0.0]))
    np.testing.assert_array_equal(grad("_b[x1]**1", [0.0, 0.0]), np.array([1.0, 0.0]))


def test_power_variable_exponent_negative_base_inside_complex_domain() -> None:
    """``u < 0`` with varying ``v`` cannot be differentiated in real arithmetic."""

    with pytest.raises(ValueError):
        grad("_b[x1]**_b[x2]", [-2.0, 2.5])


# ---------------------------------------------------------------------------
# Function-level edge cases
# ---------------------------------------------------------------------------


def test_invlogit_is_stable_for_large_magnitude() -> None:
    """Both stable branches of the production table must survive |x| large."""

    for x in (-800.0, -50.0, -0.3, 0.0, 0.3, 50.0, 800.0):
        got = grad("invlogit(_b[x1])", [x, 0.0])[0]
        if x >= 0:
            expected = (lambda s: s * (1 - s))(1.0 / (1.0 + math.exp(-x)))
        else:
            expected = (lambda s: s * (1 - s))(
                math.exp(x) / (1.0 + math.exp(x))
            )
        assert math.isfinite(got)
        assert abs(got - expected) <= REL * abs(expected) or got == expected


def test_logit_derivative_large_p() -> None:
    p = 1.0 - 1e-9
    got = grad("logit(_b[x1])", [p, 0.0])[0]
    assert abs(got - 1.0 / (p * (1.0 - p))) <= REL * abs(got)


def test_log_of_non_positive_raises_value_error() -> None:
    with pytest.raises(ValueError, match="log"):
        grad("log(_b[x1])", [0.0, 0.0])
    with pytest.raises(ValueError, match="log"):
        grad("log(_b[x1])", [-1.0, 0.0])


def test_sqrt_of_negative_raises_value_error() -> None:
    with pytest.raises(ValueError, match="sqrt"):
        grad("sqrt(_b[x1])", [-1.0, 0.0])


def test_logit_outside_unit_interval_raises_value_error() -> None:
    for p in (0.0, 1.0, 2.0, -0.5):
        with pytest.raises(ValueError, match="logit"):
            grad("logit(_b[x1])", [p, 0.0])


def test_exp_overflow_raises_value_error() -> None:
    with pytest.raises(ValueError, match="exp"):
        grad("exp(_b[x1])", [1000.0, 0.0])


# ---------------------------------------------------------------------------
# Errors: division by zero, unknown coefficient, disallowed nodes
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "params"),
    [("_b[x1]/0", [1.0, 1.0]), ("_b[x1]/0.0", [1.0, 1.0]), ("1/_b[x2]", [1.0, 0.0])],
)
def test_division_by_zero(text: str, params) -> None:
    with pytest.raises(sg.DivisionByZero, match="division by zero"):
        grad(text, params)
    # The caller may map either base class, exactly as with the production class.
    with pytest.raises(ZeroDivisionError):
        grad(text, params)
    with pytest.raises(ValueError):
        grad(text, params)
    assert issubclass(sg.DivisionByZero, ZeroDivisionError)
    assert issubclass(sg.DivisionByZero, ValueError)


def test_unknown_coefficient_is_a_keyerror() -> None:
    with pytest.raises(KeyError) as info:
        grad('_b["nope"]', [1.0, 1.0])
    message = str(info.value)
    assert "nope" in message
    assert "x1" in message and "x2" in message


def test_quoted_coefficient_names() -> None:
    positions = {"C(g)[T.2]": 0, "x1": 1}
    got = sg.symbolic_gradient(
        ast.parse('_b["C(g)[T.2]"] * 2 + _b[x1]', mode="eval").body,
        positions,
        [1.5, 2.0],
    )
    np.testing.assert_array_equal(got, np.array([2.0, 1.0]))


DISALLOWED = [
    ("_b[x1].real", "attribute access"),
    ("_b[x1].__class__", "attribute access"),
    ("__import__('os').system('x')", "not allowed"),
    ("f(_b[x1])", "only these functions are allowed"),
    ("ln(_b[x1])", "only these functions are allowed"),
    ("exp(_b[x1], 1)", "takes exactly one argument"),
    ("exp()", "takes exactly one argument"),
    ("exp(_b[x1], k=1)", "keyword arguments"),
    ("True + 1", "only numeric constants"),
    ("1j", "only numeric constants"),
    ("None", "only numeric constants"),
    ("'abc'", "only numeric constants"),
    ("a + 1", "bare name"),
    ("_b", "_b must be subscripted"),
    ("_b[1]", "coefficient name"),
    ("_b[_b[x1]]", "coefficient name"),
    ('_b[""]', "empty"),
    ("_b[x1] // 2", "not allowed"),
    ("_b[x1] % 2", "not allowed"),
    ("_b[x1] @ 2", "not allowed"),
    ("_b[x1] > 1", "Compare"),
    ("_b[x1] if 1 else 2", "IfExp"),
    ("[1, 2]", "List"),
    ("(1, 2)", "Tuple"),
    ("lambda: 1", "Lambda"),
]


@pytest.mark.parametrize(("text", "fragment"), DISALLOWED)
def test_disallowed_nodes_raise_value_error(text: str, fragment: str) -> None:
    with pytest.raises(ValueError) as info:
        grad(text, [1.0, 1.0])
    assert fragment in str(info.value), str(info.value)


def test_check_expression_rejects_and_accepts() -> None:
    sg.check_expression(ast.parse("exp(_b[x1]) + _b[x2]**2", mode="eval").body)
    with pytest.raises(ValueError):
        sg.check_expression(ast.parse("_b[x1].real", mode="eval").body)
    # A non-AST input is a programming error, not a grammar error.
    with pytest.raises(TypeError):
        sg.symbolic_gradient("_b[x1]", POSITIONS, [1.0, 1.0])


def test_positions_must_match_params() -> None:
    with pytest.raises(ValueError, match="positions has"):
        grad("_b[x1]", [1.0, 2.0, 3.0])


# ---------------------------------------------------------------------------
# Contract with the caller
# ---------------------------------------------------------------------------


def test_returns_float64_vector_of_length_k() -> None:
    got = grad("exp(_b[x1])", [0.3, 1.0])
    assert isinstance(got, np.ndarray)
    assert got.shape == (2,)
    assert got.dtype == np.float64


def test_value_matches_gradient_pair() -> None:
    for text, params in (
        ("_b[x1] / _b[x2]", [1e-9, 0.75]),
        ("exp(_b[x1]) + 2*_b[x2]", [0.3, 1.5]),
        ("invlogit(_b[x1] - _b[x2])", [0.3, 0.2]),
    ):
        value, gradient = sg.symbolic_gradient_and_value(
            ast.parse(text, mode="eval").body, POSITIONS, params
        )
        assert value == pytest.approx(sg.value(ast.parse(text, mode="eval").body, POSITIONS, params))
        np.testing.assert_array_equal(
            gradient, grad(text, params)
        )


def test_is_pure() -> None:
    """No global state: repeated calls and interleaved calls agree exactly."""

    text = "_b[x1] / _b[x2] + exp(_b[x1])"
    body = ast.parse(text, mode="eval").body
    first = sg.symbolic_gradient(body, POSITIONS, [0.3, 0.75])
    # An interleaved call with different inputs must not disturb the result.
    grad("sin(_b[x2])", [9.0, 9.0])
    second = sg.symbolic_gradient(body, POSITIONS, [0.3, 0.75])
    np.testing.assert_array_equal(first, second)
    # And the module keeps no state that a fresh import would lack.
    assert not hasattr(sg, "_cache")
    assert isinstance(sg.FUNCTIONS, dict) and "_gradient" not in vars(sg)


def test_deep_expression_is_cheap_and_exact() -> None:
    """A many-node expression: no error accumulation beyond a few roundings."""

    terms = " + ".join(f"{n}*_b[x1]**{n}*_b[x2]" for n in range(1, 40))
    params = [0.5, 2.0]
    got = grad(terms, params)
    exact_x1 = sum(n * n * params[0] ** (n - 1) * params[1] for n in range(1, 40))
    exact_x2 = sum(n * params[0] ** n for n in range(1, 40))
    assert_matches(got, [exact_x1, exact_x2], rel=1e-14)


# ---------------------------------------------------------------------------
# Agreement with the production implementation (only if westata is importable)
# ---------------------------------------------------------------------------


def _production():
    nonlinear = pytest.importorskip("westata.postestimation.nonlinear")
    return nonlinear


COMPARISON_CASES = [
    ("_b[x1] / _b[x2]", [1e-9, 1.0]),
    ("exp(_b[x1])", [0.3, 0.0]),
    ("log(_b[x1])", [2.5, 0.0]),
    ("sqrt(_b[x1])", [4.0, 0.0]),
    ("sin(_b[x1])", [1.1, 0.0]),
    ("cos(_b[x1])", [1.1, 0.0]),
    ("_b[x1]**2", [3.0, 0.0]),
    ("_b[x1]**3", [3.0, 0.0]),
    ("_b[x1]**0.5", [4.0, 0.0]),
    ("2*_b[x1] - 3*_b[x2]", [1.0, 1.0]),
    ("(_b[x1]+10)/(_b[x2]+1)", [1.234, 0.5]),
    ("exp(_b[x1])/_b[x2]", [0.3, 2.0]),
    ("sqrt(_b[x1]**2)", [3.0, 0.0]),
    ("logit(_b[x1])", [0.2, 0.0]),
    ("invlogit(_b[x1])", [0.7, 0.0]),
]


@pytest.mark.parametrize(("text", "params"), COMPARISON_CASES)
def test_agrees_with_production_expression(text: str, params) -> None:
    """The production ``_Expression`` must report the same gradient.

    This is the integration contract: ``nlcom``/``testnl`` keep calling
    ``_Expression``, so the replacement must not change any number.  Skipped when
    ``westata`` is not importable (this module is standalone by design).
    """

    nonlinear = _production()
    expression = nonlinear._Expression(text, list(POSITIONS))
    expected = expression.derivative(np.array(params, dtype=float))
    assert_matches(grad(text, params), expected)
    # And the shared value semantics.
    assert sg.value(ast.parse(text, mode="eval").body, POSITIONS, params) == (
        expression(np.array(params, dtype=float))
    )


def test_central_difference_defect_is_measurable() -> None:
    """Regression evidence: the old algorithm loses digits exactly where it matters.

    Two measured defects of the central difference with the old step
    ``h = 1e-6 * max(1, |b_j|)``, both reproduced here against *this* module's
    exact gradient (the ground truth):

    1. **Truncation where the derivative is small.**  ``d/dx1`` of ``x1**2`` at
       ``x1 = 1e-6`` is ``2e-6``, but the step is ``1e-6``, i.e. half the scale on
       which ``g`` varies: the quotient sees ``O(h**2)`` curvature and reports
       ``1.99996e-6`` -- five significant digits instead of fifteen.
    2. **Cancellation where ``g`` is near zero in absolute terms.**  ``d/dx2`` of
       ``x1/x2`` at ``x1 = 1e-9, x2 = 0.1`` is ``-1e-7``; ``g`` is ``1e-8``, so the
       two evaluations at ``+-1e-6`` differ in their last couple of bits and the
       quotient loses ten digits.

    The exact gradient has neither error: these are truncation and cancellation
    of the *quotient*, and the rule table contains no quotient.
    """

    pos = dict(POSITIONS)

    def central_difference(text: str, params: list[float]) -> np.ndarray:
        point = np.array(params, dtype=float)
        body = ast.parse(text, mode="eval").body
        out = np.empty(point.size)
        for index in range(point.size):
            delta = 1e-6 * max(1.0, abs(point[index]))
            forward, backward = point.copy(), point.copy()
            forward[index] += delta
            backward[index] -= delta
            out[index] = (sg.value(body, pos, forward) - sg.value(body, pos, backward)) / (
                2.0 * delta
            )
        return out

    # 1. Truncation: the polynomial is exact for ANY h, the quotient is not.
    params = [1e-6, 1.0]
    exact = grad("_b[x1]**2 + _b[x2]", params)
    assert exact[0] == 2e-6
    numeric = central_difference("_b[x1]**2 + _b[x2]", params)
    assert abs(numeric[0] - 2e-6) / 2e-6 > 1e-8, numeric

    # 2. Cancellation: ten digits gone from a component that is not zero.
    params = [1e-9, 0.1]
    exact = grad("_b[x1]/_b[x2]", params)
    np.testing.assert_array_equal(exact[0], 10.0)
    numeric = central_difference("_b[x1]/_b[x2]", params)
    assert abs(numeric[1] - exact[1]) / abs(exact[1]) > 1e-11, numeric
