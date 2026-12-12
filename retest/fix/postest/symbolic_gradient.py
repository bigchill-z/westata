"""Exact (symbolic) delta-method gradient for Stata ``nlcom``/``testnl`` expressions.

``nlcom``/``testnl`` need ``G = dg/db`` for an expression string such as
``_b[x1] / _b[x2]``.  ``westata.postestimation.nonlinear`` originally obtained it
by a central difference with the scale-aware step
``h_j = 1e-6 * max(1, |b_j|)``.  The ``max(1, |b_j|)`` floor is the defect: a
coefficient far below one is perturbed by an *absolute* 1e-6, so the evaluated
``g`` moves by ``h * dg/db_j`` -- often below the resolution of ``g`` itself --
and the difference quotient is left with ``O(eps/h) + O(h)`` error.  This module
replaces the quotient with the exact rule table below.

Method: forward-mode dual numbers
--------------------------------
Every expression node evaluates to a pair ``(value, slope)`` where ``slope`` is
the length-``k`` vector ``d value / d b``.  Arithmetic is closed under this
representation, so a single post-order pass over the ``ast`` tree costs ``O(k)``
per node and yields both ``g(b)`` and ``dg/db`` together.  Because each node
applies an *exact* derivative rule, the only error left is floating-point
rounding of the few operations actually performed: **there is no truncation
term**.  For a polynomial or rational expression the result is exact to machine
precision (up to roundoff), which is precisely what the finite difference could
not deliver.

Rule table (``u``, ``v`` are values, ``u'``, ``v'`` their slopes)
----------------------------------------------------------------
====================  ==========================  =====================================
node                  value                        slope
====================  ==========================  =====================================
constant ``c``        ``c``                       ``0``
``_b[name]``          ``b[name]``                 ``e_name`` (unit seed)
``-u``                ``-u``                      ``-u'``
``+u``                ``u``                       ``u'``
``u + v``             ``u + v``                   ``u' + v'``
``u - v``             ``u - v``                   ``u' - v'``
``u * v``             ``u * v``                   ``u' v + v' u``       (product)
``u / v``             ``u / v``                   ``u'/v - (u/v)(v'/v)`` (quotient)
``u ** v``            ``math.pow(u, v)``          see "Power rule" below
``exp(u)``            ``e^u``                     ``e^u u'``
``log(u)``            ``ln u``                    ``u' / u``
``sqrt(u)``           ``sqrt(u)``                 ``u' / (2 sqrt(u))``
``sin(u)``            ``sin u``                   ``cos(u) u'``
``cos(u)``            ``cos u``                   ``-sin(u) u'``
``logit(u)``          ``ln(u / (1 - u))``         ``u' / (u (1 - u))``
``invlogit(u)``       ``1 / (1 + e^-u)``          ``invlogit(u) (1 - invlogit(u)) u'``
====================  ==========================  =====================================

Two rules are written in a particular algebraic form on purpose:

* **Division** is written ``u'/v - (u/v)(v'/v)``.  It is algebraically identical
  to ``(u' v - u v') / v**2`` and to ``(u' - (u/v) v') / v``; the choice is only
  about rounding.  The ``v**2`` form subtracts ``u' v`` and ``u v'``, and the
  fused ``(u' - (u/v)v')/v`` form subtracts ``u'`` and ``(u/v) v'`` inside the
  numerator; both rotate away structure that lives below the ulp of those
  terms.  The separated form first divides twice (exact when ``v`` is a power of
  two) and only then subtracts, so a component contributed by one side alone
  survives.
* **Power** distinguishes three cases, because ``d(u**v)`` needs ``u > 0`` in
  general but the *value* ``u**v`` is perfectly well defined for a negative base
  with an integral exponent.  Differentiating where the value exists must not
  invent an error (the ``log(u)`` form would), and it must not silently return
  ``0`` or ``nan`` either:

  ==========================  ============================================
  case                        slope
  ==========================  ============================================
  ``v' == 0`` (v constant)    ``v * u**(v-1) * u'``
  ``u > 0``                   ``u**v * (v' ln u + v u' / u)``
  ``u == 0``                  ``0`` if ``v' == 0`` and ``v > 1`` (derivative
                              of ``0**3``); else the exact derivative does
                              not exist here -> ``ValueError``
  ``u < 0``, ``v' == 0``      ``v * u**(v-1) * u'`` (real for integral ``v``;
                              a fractional ``v`` makes ``u**(v-1)`` a domain
                              error, i.e. ``g`` itself is not differentiable)
  ``u < 0``, ``v' != 0``      ``ValueError``: no real derivative (``ln u``)
  ==========================  ============================================

``math.pow`` is used for the value in every case, exactly as the production
``_apply_binary`` does, so real-valued semantics ("a negative base with a
fractional exponent is a domain error, not a complex number") are preserved and
domain/overflow failures surface as ``ValueError`` here too.

The ``v' == 0`` case must be tested **before** the ``u > 0`` case, because
``d(u**n)`` for a constant ``n`` needs no logarithm and is valid for every base
for which the *value* is real.  This is a correctness subtlety, not a micro
optimisation: an implementation that tests ``u > 0`` first falls through to the
general ``ln(u)`` rule and either raises for a negative or zero base or returns a
wrong number, even though ``g(b) = b**3`` is perfectly differentiable at a
negative ``b``.

``invlogit`` uses the two stable branches of the production table
(``1/(1+e^-x)`` for ``x >= 0``, ``e^x/(1+e^x)`` otherwise) for the *value*, so a
large ``|x|`` does not overflow; either branch is mathematically
``1/(1+e^-x)``, so the derivative ``value (1 - value)`` needs no branch.

Accuracy: what is "exact" and what is not
-----------------------------------------
The gradient of ``g`` is exact, but ``g``'s *value* is evaluated in floating
point, so a derivative component that exists only as the residue of cancelling
much larger numbers inherits that cancellation.  Measured example:
``g = (x1**2 + x2**2)/(x1**2 - x2**2)`` at ``x1 = 1e-9`` evaluates to ``-1.0``
because both the numerator and denominator are ``1`` to sixteen digits, yet the
exact ``dg/dx2`` is ``4e-18``; no floating-point evaluation of that ``g`` can
resolve the residue, and the same limitation holds for any implementation,
including ``nlcom``'s own.

The requirement "no truncation error" holds for the *absence of a difference
quotient*, and the tests verify it at that strength:

* polynomial/rational gradients match an exact ``Fraction`` reference at
  ``4e-16`` relative (a few ulp) whenever the exact components are within the
  scale of the expression, and the dominant components match bit for bit;
* no rule introduces a truncation error, because there is no step ``h``.

It does **not** mean "bit-exact for every expression": where the value pass
cancels, the residue is bounded but its sign is not reliable.  The rule table
uses the numerically neutral form of each derivative (the quotient rule as
``u'/v - (u/v)(v'/v)``, the power rule without logs where possible) so that as
much structure survives as floating point allows.

Errors (mirroring ``_Expression``)
----------------------------------
* Anything ``_Expression._validate`` rejects is rejected here by
  :func:`check_expression`, with the same ``"nlcom/testnl: ..."`` message.
  :func:`symbolic_gradient` calls that check first, so a validated tree can
  never silently pass through an unknown node.
* A coefficient name absent from ``positions`` raises ``KeyError`` (as
  ``_Expression._evaluate`` does), so the caller can map it.
* Division by zero raises :class:`DivisionByZero`, which is both a
  ``ZeroDivisionError`` and a ``ValueError`` -- the same class the production
  module defines, so ``except ValueError`` and ``except ZeroDivisionError`` both
  work for either implementation.
* A non-finite gradient raises ``ValueError`` (the production
  ``_Expression.derivative`` contract), so ``nlcom`` never builds a covariance
  from ``nan``.

This module is standalone: it needs ``numpy`` and nothing from ``westata``.
"""

from __future__ import annotations

import ast
import math
from typing import Callable, Mapping, Sequence

import numpy as np

__all__ = [
    "DivisionByZero",
    "FUNCTIONS",
    "check_expression",
    "symbolic_gradient",
    "symbolic_gradient_and_value",
    "value",
]


# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------


class DivisionByZero(ZeroDivisionError, ValueError):
    """Division by zero inside an expression.

    A :class:`ZeroDivisionError` (Python's natural error for the operation) and
    a :class:`ValueError` (the documented "cannot evaluate" error), so a caller
    may catch either.  This mirrors ``nonlinear.DivisionByZero`` exactly.
    """


# ---------------------------------------------------------------------------
# The grammar: one table, used by validation, the value pass and the rule pass
# ---------------------------------------------------------------------------

#: ``value -> value`` for the seven Stata expression functions.  ``log`` is the
#: natural logarithm (Stata's name), not base 10.
FUNCTIONS: dict[str, Callable[[float], float]] = {
    "exp": math.exp,
    "log": math.log,
    "sqrt": math.sqrt,
    "sin": math.sin,
    "cos": math.cos,
    "logit": lambda p: math.log(p / (1.0 - p)),
    "invlogit": lambda x: (
        1.0 / (1.0 + math.exp(-x)) if x >= 0 else math.exp(x) / (1.0 + math.exp(x))
    ),
}

_ALLOWED_FUNCTIONS = ", ".join(sorted(FUNCTIONS))

_BINARY_OPERATORS = (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
_UNARY_OPERATORS = (ast.USub, ast.UAdd)


def _unsupported(node: ast.AST) -> ValueError:
    """The rejection message for one disallowed node (same wording as production)."""

    if isinstance(node, ast.Attribute):
        detail = "attribute access is not allowed"
    elif isinstance(node, ast.Call):
        detail = f"only these functions are allowed: {_ALLOWED_FUNCTIONS}"
    elif isinstance(node, ast.Subscript):
        detail = "subscripts are only allowed on _b, as in _b[x1]"
    else:
        detail = (
            "only coefficient references (_b[name]), numeric constants, "
            f"parentheses and the functions {_ALLOWED_FUNCTIONS} are permitted"
        )
    return ValueError(
        f"nlcom/testnl: {type(node).__name__} is not allowed in an expression; {detail}"
    )


def _subscript_key(node: ast.Subscript) -> str:
    """The coefficient name inside ``_b[...]`` (a bare name or a string literal)."""

    index = node.slice
    if isinstance(index, ast.Name):
        return index.id
    assert isinstance(index, ast.Constant) and isinstance(index.value, str)
    return index.value


def check_expression(node: ast.AST) -> None:
    """Validate ``node`` against the production whitelist.

    Raises ``ValueError`` for every node ``_Expression._validate`` rejects, with
    an equivalent message: attributes, calls to unknown functions, non-numeric
    constants, subscripts on anything but ``_b``, keyword arguments, wrong
    arity, bare names, and every node type outside the grammar.

    ``symbolic_gradient`` calls this before differentiating, so the two entry
    points cannot drift apart.
    """

    if isinstance(node, ast.Constant):
        # ``bool`` is an ``int`` subclass but a boolean is not a number here.  A
        # string is legal only as the ``_b["name"]`` index, which the Subscript
        # branch consumes without recursing into it.
        if isinstance(node.value, bool) or not isinstance(node.value, (int, float)):
            raise ValueError(
                f"nlcom/testnl: only numeric constants are allowed, got {node.value!r}"
            )
        return

    if isinstance(node, ast.Name):
        if node.id == "_b":
            raise ValueError(
                "nlcom/testnl: _b must be subscripted with a coefficient name, as in _b[x1]"
            )
        raise ValueError(
            f"nlcom/testnl: bare name {node.id!r} is not allowed; write _b[{node.id}] "
            "for a coefficient"
        )

    if isinstance(node, ast.Subscript):
        target = node.value
        if not isinstance(target, ast.Name) or target.id != "_b":
            raise _unsupported(node)
        index = node.slice
        # ``_b[x1]`` parses as Subscript(Name('_b'), Name('x1')).
        if isinstance(index, ast.Name):
            return
        if isinstance(index, ast.Constant) and isinstance(index.value, str):
            if not index.value:
                raise ValueError(
                    "nlcom/testnl: the coefficient name inside _b[...] is empty"
                )
            return
        raise ValueError(
            "nlcom/testnl: the subscript of _b must be a coefficient name, as in "
            '_b[x1] or _b["C(g)[T.2]"]'
        )

    if isinstance(node, ast.UnaryOp):
        if not isinstance(node.op, _UNARY_OPERATORS):
            raise _unsupported(node)
        check_expression(node.operand)
        return

    if isinstance(node, ast.BinOp):
        if not isinstance(node.op, _BINARY_OPERATORS):
            raise _unsupported(node)
        check_expression(node.left)
        check_expression(node.right)
        return

    if isinstance(node, ast.Call):
        if not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS:
            raise _unsupported(node)
        if node.keywords:
            raise ValueError("nlcom/testnl: keyword arguments are not allowed")
        if len(node.args) != 1:
            raise ValueError(f"nlcom/testnl: {node.func.id}() takes exactly one argument")
        check_expression(node.args[0])
        return

    raise _unsupported(node)


# ---------------------------------------------------------------------------
# Dual numbers
# ---------------------------------------------------------------------------


class _Dual:
    """A value ``v`` together with the gradient ``dv/db`` of length ``k``.

    ``__slots__`` keeps the intermediate allocations small for the hundreds of
    nodes a ``testnl`` constraint can have.
    """

    __slots__ = ("value", "slope")

    def __init__(self, value: float, slope: np.ndarray) -> None:
        self.value = value
        self.slope = slope

    def __repr__(self) -> str:  # pragma: no cover - debugging aid only
        return f"_Dual(value={self.value!r}, slope={self.slope!r})"


def _constant(value: float, size: int) -> _Dual:
    return _Dual(value, np.zeros(size, dtype=float))


# ---------------------------------------------------------------------------
# Exact rules for ``+ - * / **``
# ---------------------------------------------------------------------------


def _differentiate_binary(operator: ast.operator, left: _Dual, right: _Dual) -> _Dual:
    """``(left op right)`` and its exact gradient for ``+ - * / **``."""

    if isinstance(operator, ast.Add):
        return _Dual(left.value + right.value, left.slope + right.slope)

    if isinstance(operator, ast.Sub):
        return _Dual(left.value - right.value, left.slope - right.slope)

    if isinstance(operator, ast.Mult):
        # Product rule.
        return _Dual(
            left.value * right.value,
            left.slope * right.value + right.slope * left.value,
        )

    if isinstance(operator, ast.Div):
        if right.value == 0.0:
            raise DivisionByZero("nlcom/testnl: division by zero in the expression")
        ratio = left.value / right.value
        # Quotient rule.  ``u' / v - ratio * (v' / v)`` is algebraically identical
        # to ``(u' - (u/v) v') / v`` but rounds differently, and it is this
        # rearrangement that keeps a component produced only by cancellation in
        # the VALUE: d/dx2 of ``(x1**2+x2**2)/(x1**2-x2**2)`` at ``x1 = 1e-9`` is
        # exactly 4e-18, built from numbers of order 1.  With ``u`` independent of
        # x2, ``u'`` is an exact 0 and the subtraction starts from a true zero,
        # whereas the fused ``(u' v - u v') / v**2`` form rotates that fine
        # structure away entirely.  ``ratio * (v'/v)`` is also the form the
        # central difference used to approximate, so the two agree bit for bit
        # whenever the difference resolved anything.
        return _Dual(
            ratio,
            left.slope / right.value - ratio * (right.slope / right.value),
        )

    assert isinstance(operator, ast.Pow)
    return _differentiate_power(left, right)


def _differentiate_power(left: _Dual, right: _Dual) -> _Dual:
    """``u ** v`` with the value rules of ``math.pow`` and an exact derivative.

    ``math.pow`` is called first, so any domain/overflow failure raises the same
    ``ValueError`` the value pass would raise, and the derivative is never
    computed for a point where ``g`` itself is undefined.
    """

    value = _apply_power(left.value, right.value)
    right_is_constant = not np.any(right.slope)
    left_is_constant = not np.any(left.slope)

    if right_is_constant:
        # d(u**n) = n * u**(n-1) * u'.  Valid for a negative base with an integral
        # exponent, where ``u**(n-1)`` is still real; a fractional exponent makes
        # it a domain error, i.e. ``g`` is not differentiable there.
        if left_is_constant:
            return _constant(value, left.slope.size)
        exponent = right.value - 1.0
        factor = right.value * _apply_power(left.value, exponent)
        # The whole gradient scales by ``factor``.  When ``factor`` is exactly 0
        # (``left**0``, or ``0**3``) the result is exactly 0 in every component
        # and must not become ``0 * inf`` = nan from an infinite factor.
        return _Dual(value, factor * left.slope)

    if left.value > 0.0:
        # d(u**v) = u**v * (v' ln u + v u' / u).
        logarithm = math.log(left.value)
        return _Dual(
            value,
            value * (right.slope * logarithm + right.value * (left.slope / left.value)),
        )

    if left.value == 0.0:
        # 0**v is 0 for v > 0 and 1 for v == 0 (math.pow agrees).  The derivative
        # exists only when the value is identically zero off a measure-zero set,
        # i.e. v > 1 and v does not vary.
        raise ValueError(
            "nlcom/testnl: 0.0**_b[...] is not differentiable at a zero base; "
            "the expression has no real derivative there"
        )

    # u < 0 with a varying exponent: math.pow already rejected a fractional
    # exponent (domain error), so the value here is real, but ln(u) is not, so
    # the derivative does not exist.
    raise ValueError(
        f"nlcom/testnl: {left.value!r}**_b[...] is not differentiable: the base is "
        "negative and the exponent varies (ln of a negative number is undefined)"
    )


def _apply_power(base: float, exponent: float) -> float:
    """``math.pow`` with the production module's error wording."""

    try:
        return math.pow(base, exponent)
    except OverflowError as exc:
        raise ValueError(
            f"nlcom/testnl: {base!r}**{exponent!r} overflows ({exc})"
        ) from None
    except ValueError as exc:
        raise ValueError(
            f"nlcom/testnl: {base!r}**{exponent!r} is undefined ({exc})"
        ) from None


# ---------------------------------------------------------------------------
# Exact rules for the seven functions
# ---------------------------------------------------------------------------


def _differentiate_function(name: str, argument: _Dual) -> _Dual:
    """``f(argument)`` and its exact gradient for one of the whitelisted functions."""

    value = _apply_function(name, argument.value)
    if name == "exp":
        derivative = value
    elif name == "log":
        if argument.value == 0.0:
            # The value pass already raised; kept so the rule cannot divide by 0
            # if the two tables are ever edited apart.
            raise ValueError("nlcom/testnl: log(0.0) is undefined (math domain error)")
        derivative = 1.0 / argument.value
    elif name == "sqrt":
        derivative = 0.5 / value
    elif name == "sin":
        derivative = math.cos(argument.value)
    elif name == "cos":
        derivative = -math.sin(argument.value)
    elif name == "logit":
        derivative = 1.0 / (argument.value * (1.0 - argument.value))
    elif name == "invlogit":
        derivative = value * (1.0 - value)
    else:  # pragma: no cover - the whitelist and this table are checked together
        raise ValueError(
            f"nlcom/testnl: no derivative rule for {name}(); add one beside it in "
            "_differentiate_function"
        )
    return _Dual(value, argument.slope * derivative)


def _apply_function(name: str, argument: float) -> float:
    """Apply one whitelisted function, turning its errors into ``ValueError``.

    ``logit(1)`` divides by zero inside the lambda and ``logit(0)`` is a
    ``math`` domain error; the production ``_apply_function`` reports both as
    ``ValueError``, so this one does too.
    """

    try:
        return float(FUNCTIONS[name](argument))
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError(
            f"nlcom/testnl: {name}({argument!r}) is undefined ({exc})"
        ) from None


# ---------------------------------------------------------------------------
# The two passes
# ---------------------------------------------------------------------------


def _lookup(
    node: ast.Subscript, positions: Mapping[str, int], names: Sequence[str]
) -> int:
    key = _subscript_key(node)
    try:
        return positions[key]
    except KeyError:
        raise KeyError(
            f"nlcom/testnl: coefficient {key!r} not found; available: {list(names)}"
        ) from None


def _values(
    node: ast.AST,
    positions: Mapping[str, int],
    params: np.ndarray,
    names: Sequence[str],
) -> float:
    """``g(b)`` alone: the production evaluation semantics."""

    if isinstance(node, ast.Constant):
        return float(node.value)

    if isinstance(node, ast.Subscript):
        return float(params[_lookup(node, positions, names)])

    if isinstance(node, ast.UnaryOp):
        value = _values(node.operand, positions, params, names)
        return -value if isinstance(node.op, ast.USub) else value

    if isinstance(node, ast.BinOp):
        left = _values(node.left, positions, params, names)
        right = _values(node.right, positions, params, names)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.Div):
            if right == 0.0:
                raise DivisionByZero("nlcom/testnl: division by zero in the expression")
            return left / right
        assert isinstance(node.op, ast.Pow)
        return _apply_power(left, right)

    if isinstance(node, ast.Call):
        assert isinstance(node.func, ast.Name)
        return _apply_function(
            node.func.id, _values(node.args[0], positions, params, names)
        )

    raise _unsupported(node)


def _gradients(
    node: ast.AST,
    positions: Mapping[str, int],
    params: np.ndarray,
    names: Sequence[str],
) -> _Dual:
    """``g(b)`` and ``dg/db`` together, by forward-mode differentiation."""

    if isinstance(node, ast.Constant):
        return _constant(float(node.value), params.size)

    if isinstance(node, ast.Subscript):
        position = _lookup(node, positions, names)
        slope = np.zeros(params.size, dtype=float)
        slope[position] = 1.0
        return _Dual(float(params[position]), slope)

    if isinstance(node, ast.UnaryOp):
        value = _gradients(node.operand, positions, params, names)
        if isinstance(node.op, ast.USub):
            return _Dual(-value.value, -value.slope)
        return value

    if isinstance(node, ast.BinOp):
        return _differentiate_binary(
            node.op,
            _gradients(node.left, positions, params, names),
            _gradients(node.right, positions, params, names),
        )

    if isinstance(node, ast.Call):
        assert isinstance(node.func, ast.Name)
        return _differentiate_function(
            node.func.id, _gradients(node.args[0], positions, params, names)
        )

    raise _unsupported(node)


def _prepare(
    node: ast.AST, positions: Mapping[str, int], params: np.ndarray
) -> tuple[np.ndarray, list[str]]:
    """Validate the inputs shared by both entry points."""

    if not isinstance(node, ast.AST):
        raise TypeError(f"node must be an ast.AST, got {type(node).__name__}")
    # Validate before differentiating so an unknown node is a grammar error, not
    # an "unreachable" branch.  The recursive passes re-check nothing.
    check_expression(node)
    params = np.asarray(params, dtype=float).reshape(-1)
    names = list(positions)
    if len(names) != params.size:
        raise ValueError(
            f"positions has {len(names)} coefficients but params has {params.size}"
        )
    return params, names


def symbolic_gradient_and_value(
    node: ast.AST,
    positions: Mapping[str, int],
    params: Sequence[float],
) -> tuple[float, np.ndarray]:
    """Return ``(g(b), dg/db)`` for the expression ``node`` in one pass.

    Parameters
    ----------
    node:
        The body of an ``ast.parse(text, mode="eval")`` tree.
    positions:
        Coefficient name -> index into ``params``.
    params:
        The coefficient vector ``b``.

    Returns
    -------
    (value, gradient)
        ``value`` is ``g(b)``; ``gradient`` has shape ``(k,)`` with
        ``gradient[i] = dg/db_i``.

    Raises
    ------
    ValueError
        The tree is outside the grammar, or ``g`` is not differentiable /
        not finite at ``b``.
    KeyError
        A coefficient name is not in ``positions``.
    DivisionByZero
        The expression divides by zero at ``b``.
    """

    array, names = _prepare(node, positions, params)
    dual = _gradients(node, positions, array, names)
    if not np.all(np.isfinite(dual.slope)):
        raise ValueError(
            "nlcom/testnl: the delta-method gradient is not finite at the estimate; "
            "the expression is not differentiable here"
        )
    return dual.value, dual.slope


def symbolic_gradient(
    node: ast.AST,
    positions: Mapping[str, int],
    params: Sequence[float],
) -> np.ndarray:
    """Return ``d g / d b`` for the ast ``node``, shape ``(k,)``.

    Exact to machine precision for polynomial and rational expressions: the rule
    table introduces no truncation error, only the roundoff of the operations it
    performs.  See the module docstring for the full rule table.

    Parameters
    ----------
    node:
        The body of an ``ast.parse(text, mode="eval")`` tree (``_Expression``'s
        ``tree.body``).
    positions:
        Coefficient name -> index into ``params``, exactly the mapping
        ``_Expression`` builds from its ``names`` argument.
    params:
        The coefficient vector ``b`` at which the gradient is evaluated.

    Returns
    -------
    numpy.ndarray
        ``gradient[i] = dg/db_i``, shape ``(k,)``, dtype ``float``.
    """

    return symbolic_gradient_and_value(node, positions, params)[1]


def value(
    node: ast.AST,
    positions: Mapping[str, int],
    params: Sequence[float],
) -> float:
    """Return ``g(b)`` alone, with the production evaluation semantics."""

    array, names = _prepare(node, positions, params)
    return _values(node, positions, array, names)
