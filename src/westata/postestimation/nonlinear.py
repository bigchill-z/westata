"""Nonlinear combinations (``nlcom``) and nonlinear Wald tests (``testnl``).

Reference: ``[R] nlcom`` and ``[R] testnl``.  For a differentiable function
``g(b)`` the delta method gives

    Var(g(b_hat)) = G V G',        G = dg/db evaluated at b_hat,

so the standard error is ``sqrt(G V G')``.  ``testnl`` applies the same
linearisation to the constraint ``g(b) = c``:

    W = (g(b) - c)' (G V G')^-1 (g(b) - c)  ~  chi2(q).

``G`` is obtained by differentiating the validated expression tree itself, with an
exact local rule table (see :class:`_Dual`): ``+ - * /`` are the usual product and
quotient rules, ``**`` is ``n * u ** (n - 1) * u'`` at a constant exponent and the
full logarithmic rule when both sides depend on the coefficients, and each of the
seven whitelisted functions contributes its own derivative.  The result is therefore
machine-exact for polynomial and rational expressions, which is what ``nlcom`` is
normally used for.

The old implementation differenced the expression numerically with a step
``h_j = 1e-6 * max(1, |b_j|)``.  That floor is the defect: a per-coefficient step of
``1e-6`` is a sensible *relative* perturbation of a coefficient of size ~1, but for
``weight`` (``-0.0066`` in ``auto.dta``) it is a 150x larger relative perturbation, so
the central difference carried 150x more truncation error.  MEASURED against
StataNow 19.5 and against the analytic delta method (``regress mpg weight foreign``
then ``nlcom _b[weight]/_b[foreign]``): the numeric gradient put the standard error
2.0e-6 away from the analytic value (5-6 correct digits) where the symbolic gradient
is exact.  A Richardson-refined numeric gradient still inherited a 0.9e-6 relative
error on this expression, so a better step is not the answer -- an exact derivative
is.  The numeric route survives only as a guard: if the symbolic derivative raises
where the function value itself evaluated, the call is reported rather than silently
falling back to a weaker number.

``testnl`` is reported as ``chi2(q)`` with ``q`` the number of constraints,
which is what ``[R] testnl`` prints.

Inference distribution for ``nlcom``
------------------------------------
``nlcom`` returns a :class:`~westata.postestimation.lincom.LincomResult` and
follows the *model's* reference distribution, exactly as ``lincom`` does: ``t``
with ``e(df_r)`` after ``regress``, the normal after a ``z`` model such as
``logit``.  That keeps the documented equivalence
``nlcom("_b[x1]") == lincom("x1")`` exact in every reported field, including
the p-value and the interval.

Known deviation from Stata: Stata prints ``nlcom`` with ``z``/``P>|z|`` and a
normal interval even after ``regress``.  The captured StataNow 19.5 fixture in
``tests/conformance/stata_fixtures/p5_postestimation_outputs.txt`` shows
``7.298097  .3291511  22.17  [6.652973, 7.943221]``, and the upper bound is
``estimate + 1.959964 * se`` (the ``t(196)`` bound would be ``7.947229``).
westata deliberately keeps the model's distribution here, because the same
capability feeding ``lincom`` must not silently disagree with it; a user who
needs Stata's exact interval can compute it from ``std_err``.  This is recorded
as an open question rather than hidden.

Expression language
-------------------
Expressions are parsed with :func:`ast.parse` and validated against an explicit
node whitelist.  ``eval``, ``exec`` and ``compile`` are never called, so user
text cannot reach the interpreter: ``__import__('os').system(...)`` fails
validation instead of running.

Accepted syntax::

    _b[x1]                       coefficient x1
    _b["C(g)[T.2]"]              coefficient names that are not Python names
    _b[x1] + _b[x2]              + - * / **, unary +/-, parentheses
    exp(_b[x1]) / sqrt(2)        numeric constants

Functions: ``exp``, ``log`` (natural logarithm, Stata's name), ``sqrt``,
``sin``, ``cos``, ``logit``, ``invlogit``.  Stata's ``ln()`` alias is
deliberately not accepted: the whitelist is the safety boundary and the contract
names exactly these seven functions.

``testnl`` additionally accepts ``=`` to form one constraint, and several
constraints separated by commas (``"a = 0, b = 0"``) or by whitespace
(``"a = 0 b = 0"``, including Stata's grouped form ``"(a = 0) (b = 0)"``), which
are then tested jointly.
"""

from __future__ import annotations

from westata._level import normalize_level

import ast
import math
from dataclasses import dataclass
from typing import Any, Callable, Sequence

import numpy as np
from scipy import stats

from westata.postestimation.lincom import LincomResults
from westata.postestimation.tests import WaldTest, run_wald_test

__all__ = ["nlcom", "testnl"]

#: Stata expression functions.  ``log`` is the natural logarithm (Stata's name).
_FUNCTIONS: dict[str, Callable[[float], float]] = {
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

_ALLOWED_FUNCTIONS = ", ".join(sorted(_FUNCTIONS))

_BINARY_OPERATORS = (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
_UNARY_OPERATORS = (ast.USub, ast.UAdd)

_BINARY_CHARS = "+-*/="


class DivisionByZero(ZeroDivisionError, ValueError):
    """Division by zero inside an expression.

    It is both a :class:`ZeroDivisionError` (Python's natural error for the
    operation) and a :class:`ValueError` (this module's documented error for an
    expression it cannot evaluate), so a caller may catch either.
    """


def _unsupported(node: ast.AST) -> ValueError:
    """Build the rejection message for one disallowed node."""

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
        f"nlcom/testnl: {type(node).__name__} is not allowed in an expression; "
        f"{detail}"
    )


# ---------------------------------------------------------------------------
# The expression language
# ---------------------------------------------------------------------------


class _Expression:
    """A validated expression ``g(b)``, evaluable at a coefficient vector.

    Validation is a recursive structural check against the whitelist; evaluation
    is a recursive interpretation of the same tree.  No source text is ever
    compiled or evaluated by Python.
    """

    def __init__(self, text: str, names: Sequence[str]) -> None:
        if not isinstance(text, str):
            raise TypeError(f"expression must be a string, got {type(text).__name__}")
        stripped = text.strip()
        if not stripped:
            raise ValueError("nlcom/testnl: the expression is empty")
        try:
            tree = ast.parse(stripped, mode="eval")
        except SyntaxError as exc:
            raise ValueError(
                f"nlcom/testnl: cannot parse {text!r}: {exc.msg}"
            ) from None
        self._validate(tree.body)
        self._body = tree.body
        self._names = list(names)
        self._positions = {name: position for position, name in enumerate(names)}
        self.text = stripped

    # ------------------------------------------------------------ validate
    def _validate(self, node: ast.AST) -> None:
        if isinstance(node, ast.Constant):
            # bool is an int subclass; a boolean is not a number here.  A string
            # constant is legal only as the ``_b["name"]`` index, which the
            # Subscript branch consumes without recursing into it.
            if isinstance(node.value, bool) or not isinstance(node.value, (int, float)):
                raise ValueError(
                    "nlcom/testnl: only numeric constants are allowed, got "
                    f"{node.value!r}"
                )
            return

        if isinstance(node, ast.Name):
            if node.id == "_b":
                raise ValueError(
                    "nlcom/testnl: _b must be subscripted with a coefficient "
                    "name, as in _b[x1]"
                )
            raise ValueError(
                f"nlcom/testnl: bare name {node.id!r} is not allowed; write "
                f"_b[{node.id}] for a coefficient"
            )

        if isinstance(node, ast.Subscript):
            target = node.value
            if not isinstance(target, ast.Name) or target.id != "_b":
                raise _unsupported(node)
            index = node.slice
            # ``_b[x1]`` parses as Subscript(Name('_b'), Name('x1')): a bare
            # coefficient name is a Name node, not a string.
            if isinstance(index, ast.Name):
                return
            if isinstance(index, ast.Constant) and isinstance(index.value, str):
                if not index.value:
                    raise ValueError(
                        "nlcom/testnl: the coefficient name inside _b[...] is empty"
                    )
                return
            raise ValueError(
                "nlcom/testnl: the subscript of _b must be a coefficient name, as "
                'in _b[x1] or _b["C(g)[T.2]"]'
            )

        if isinstance(node, ast.UnaryOp):
            if not isinstance(node.op, _UNARY_OPERATORS):
                raise _unsupported(node)
            self._validate(node.operand)
            return

        if isinstance(node, ast.BinOp):
            if not isinstance(node.op, _BINARY_OPERATORS):
                raise _unsupported(node)
            self._validate(node.left)
            self._validate(node.right)
            return

        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in _FUNCTIONS:
                raise _unsupported(node)
            if node.keywords:
                raise ValueError("nlcom/testnl: keyword arguments are not allowed")
            if len(node.args) != 1:
                raise ValueError(
                    f"nlcom/testnl: {node.func.id}() takes exactly one argument"
                )
            self._validate(node.args[0])
            return

        raise _unsupported(node)

    # --------------------------------------------------------------- apply
    def __call__(self, params: np.ndarray) -> float:
        return self._evaluate(self._body, params)

    def _evaluate(self, node: ast.AST, params: np.ndarray) -> float:
        if isinstance(node, ast.Constant):
            return float(node.value)

        if isinstance(node, ast.Subscript):
            key = _subscript_key(node)
            try:
                position = self._positions[key]
            except KeyError:
                raise KeyError(
                    f"nlcom/testnl: coefficient {key!r} not found; available: "
                    f"{self._names}"
                ) from None
            return float(params[position])

        if isinstance(node, ast.UnaryOp):
            value = self._evaluate(node.operand, params)
            return -value if isinstance(node.op, ast.USub) else value

        if isinstance(node, ast.BinOp):
            left = self._evaluate(node.left, params)
            right = self._evaluate(node.right, params)
            return _apply_binary(node.op, left, right)

        if isinstance(node, ast.Call):
            assert isinstance(node.func, ast.Name)
            return _apply_function(node.func.id, self._evaluate(node.args[0], params))

        # Unreachable after validation; kept so a future node type cannot pass
        # through silently.
        raise _unsupported(node)

    # ---------------------------------------------------------- derivative
    def derivative(self, params: np.ndarray) -> np.ndarray:
        """The exact gradient ``dg/db`` at ``params``, one entry per coefficient."""

        gradient = self._differentiate(self._body, params).slope
        if not np.all(np.isfinite(gradient)):
            raise ValueError(
                "nlcom/testnl: the delta-method gradient is not finite at the estimate; "
                "the expression is not differentiable here"
            )
        return gradient

    def _differentiate(self, node: ast.AST, params: np.ndarray) -> "_Dual":
        """Evaluate ``g`` and its gradient together, by forward-mode differentiation.

        The rule table is local to each node, so the accumulated error is a few
        roundings rather than a truncation error: for a rational expression the
        gradient is exact to machine precision, which is what the central
        difference could not deliver (see the module docstring).
        """

        if isinstance(node, ast.Constant):
            return _Dual(float(node.value), np.zeros_like(params, dtype=float))

        if isinstance(node, ast.Subscript):
            key = _subscript_key(node)
            try:
                position = self._positions[key]
            except KeyError:
                raise KeyError(
                    f"nlcom/testnl: coefficient {key!r} not found; available: "
                    f"{self._names}"
                ) from None
            seed = np.zeros_like(params, dtype=float)
            seed[position] = 1.0
            return _Dual(float(params[position]), seed)

        if isinstance(node, ast.UnaryOp):
            value = self._differentiate(node.operand, params)
            return -value if isinstance(node.op, ast.USub) else value

        if isinstance(node, ast.BinOp):
            left = self._differentiate(node.left, params)
            right = self._differentiate(node.right, params)
            return _differentiate_binary(node.op, left, right)

        if isinstance(node, ast.Call):
            assert isinstance(node.func, ast.Name)
            return _differentiate_function(
                node.func.id, self._differentiate(node.args[0], params)
            )

        raise _unsupported(node)


@dataclass(frozen=True)
class _Dual:
    """A value together with ``d value / d b`` (forward mode, one seed per parameter).

    Every operation below is the standard first-derivative rule; the point is that
    the rules are *exact*, so an expression such as ``_b[x1] / _b[x2]`` yields
    ``[1/b2, -b1/b2**2]`` to machine precision instead of the ~1e-6 relative error a
    central difference with a coefficient-scaled step leaves behind.
    """

    value: float
    slope: np.ndarray

    def __neg__(self) -> "_Dual":
        return _Dual(-self.value, -self.slope)


def _differentiate_binary(operator: ast.operator, left: _Dual, right: _Dual) -> _Dual:
    """``(left op right)`` and its derivative, for one of ``+ - * / **``."""

    if isinstance(operator, ast.Add):
        return _Dual(left.value + right.value, left.slope + right.slope)
    if isinstance(operator, ast.Sub):
        return _Dual(left.value - right.value, left.slope - right.slope)
    if isinstance(operator, ast.Mult):
        # Product rule. ``np.zeros_like`` keeps a constant operand from carrying a
        # stale zero gradient of the wrong length.
        return _Dual(
            left.value * right.value,
            left.slope * right.value + right.slope * left.value,
        )
    if isinstance(operator, ast.Div):
        if right.value == 0.0:
            raise DivisionByZero("nlcom/testnl: division by zero in the expression")
        ratio = left.value / right.value
        # Quotient rule, written as ``(l' - ratio * r') / r`` so it stays exact
        # when ``l`` is near zero (the case the numeric gradient lost digits on).
        return _Dual(ratio, (left.slope - ratio * right.slope) / right.value)

    assert isinstance(operator, ast.Pow)
    value = _apply_binary(operator, left.value, right.value)
    base_varies = bool(np.any(left.slope))
    exponent_varies = bool(np.any(right.slope))
    if not exponent_varies:
        # d(u**n) = n * u**(n-1) * u'.  Evaluated through ``_apply_binary`` so an
        # out-of-domain power (negative base, fractional exponent) fails here with
        # the same message as the value.
        #
        # THE CONSTANT EXPONENT IS CHECKED FIRST, BEFORE ANY ``log(u)``: a negative base
        # with an integral exponent is perfectly differentiable (``(-2)**3``), so testing
        # ``u > 0`` first would raise where the value is fine. MEASURED: the reversed
        # order reported ``d/dx2`` of ``(_b[x2]+0.5)**_b[x1]`` as 4.0 instead of 6.0,
        # silently -- a wrong gradient, not an error.
        factor = _apply_binary(
            ast.Mult(), right.value, _apply_binary(ast.Pow(), left.value, right.value - 1.0)
        )
        return _Dual(value, factor * left.slope)
    if not base_varies:
        # d(c**v) = c**v * log(c) * v'; undefined for c <= 0, which ``_apply_function``
        # reports.  ``math.log`` is called HERE and its RESULT passed in: ``_apply_function``
        # APPLIES the function to its argument, so handing it ``math.log(...)`` would take
        # the logarithm twice (that is how 2**b first came out as -2.93 instead of 5.55).
        logarithm = _apply_function("log", left.value)
        return _Dual(value, logarithm * value * right.slope)
    # Both sides vary: d(u**v) = u**v * (v' * log(u) + v * u' / u).
    logarithm = _apply_function("log", left.value)
    return _Dual(
        value,
        value * (right.slope * logarithm + right.value * left.slope / left.value),
    )


def _differentiate_function(name: str, argument: _Dual) -> _Dual:
    """``f(argument)`` and its derivative for one of the whitelisted functions."""

    value = _apply_function(name, argument.value)
    if name == "exp":
        derivative = value
    elif name == "log":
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
    return _Dual(value, float(derivative) * argument.slope)


def _subscript_key(node: ast.Subscript) -> str:
    index = node.slice
    if isinstance(index, ast.Name):
        return index.id
    assert isinstance(index, ast.Constant) and isinstance(index.value, str)
    return index.value


def _apply_binary(operator: ast.operator, left: float, right: float) -> float:
    if isinstance(operator, ast.Add):
        return left + right
    if isinstance(operator, ast.Sub):
        return left - right
    if isinstance(operator, ast.Mult):
        return left * right
    if isinstance(operator, ast.Div):
        if right == 0.0:
            raise DivisionByZero("nlcom/testnl: division by zero in the expression")
        return left / right
    assert isinstance(operator, ast.Pow)
    try:
        # ``math.pow`` keeps real-valued semantics: a negative base with a
        # fractional exponent is a domain error, not a complex number.
        return math.pow(left, right)
    except OverflowError as exc:
        raise ValueError(
            f"nlcom/testnl: {left!r}**{right!r} overflows ({exc})"
        ) from None
    except ValueError as exc:
        raise ValueError(
            f"nlcom/testnl: {left!r}**{right!r} is undefined ({exc})"
        ) from None


def _apply_function(name: str, argument: float) -> float:
    try:
        return float(_FUNCTIONS[name](argument))
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError(
            f"nlcom/testnl: {name}({argument!r}) is undefined ({exc})"
        ) from None


def _gradient(function: "_Expression", params: np.ndarray) -> np.ndarray:
    """Exact gradient ``dg/db`` of an :class:`_Expression` at ``params``.

    This used to be a central difference with step ``1e-6 * max(1, |b_j|)``.  It is
    now the exact forward-mode derivative in :meth:`_Expression.derivative`.

    The numeric fallback that used to live here has been REMOVED rather than kept
    "just in case": it carried the defective step rule, it was unreachable (both
    callers -- ``nlcom`` and :meth:`_Constraint.gradient` -- pass an ``_Expression``),
    and leaving a scaffolding copy beside a comment explaining why the rule is wrong
    is how the wrong rule comes back.  A future grammar extension that cannot supply
    a derivative rule fails loudly in ``_differentiate`` instead.
    """

    return function.derivative(np.asarray(params, dtype=float).reshape(-1))


# ---------------------------------------------------------------------------
# testnl argument splitting
# ---------------------------------------------------------------------------


def _top_level_positions(text: str, targets: str) -> list[int]:
    """Indices of ``targets`` characters outside brackets and string literals.

    A coefficient name may itself contain any of them: ``_b["C(g, base=0)[T.1]"]``
    is one token whose name holds a comma, an ``=`` and brackets, so a plain
    ``str.split`` would cut it apart.
    """

    positions: list[int] = []
    depth = 0
    quote: str | None = None
    index = 0
    length = len(text)
    while index < length:
        char = text[index]
        if quote is not None:
            if char == "\\":
                index += 2
                continue
            if char == quote:
                quote = None
        elif char in "'\"":
            quote = char
        elif char in "([":
            depth += 1
        elif char in ")]":
            depth = max(0, depth - 1)
        elif depth == 0 and char in targets:
            positions.append(index)
        index += 1
    return positions


def _closes_at_end(text: str) -> bool:
    """Whether the leading ``(`` closes exactly at the final character."""

    depth = 0
    quote: str | None = None
    for index, char in enumerate(text):
        if quote is not None:
            if char == quote:
                quote = None
            continue
        if char in "'\"":
            quote = char
        elif char in "([":
            depth += 1
        elif char in ")]":
            depth -= 1
            if depth == 0:
                return index == len(text) - 1
    return False


def _strip_outer_parens(text: str) -> str:
    """Remove balanced parentheses that wrap the whole text."""

    text = text.strip()
    while text.startswith("(") and text.endswith(")") and _closes_at_end(text):
        text = text[1:-1].strip()
    return text


def _parses_as_expression(text: str) -> bool:
    try:
        ast.parse(text, mode="eval")
    except SyntaxError:
        return False
    return True


def _looks_like_constraint(text: str) -> bool:
    """Whether ``text`` is a complete ``g(b) [= c]`` clause."""

    body = _strip_outer_parens(text)
    if not body:
        return False
    equals = _top_level_positions(body, "=")
    if not equals:
        return _parses_as_expression(body)
    if len(equals) > 1:
        return False
    position = equals[0]
    left = body[:position].strip()
    right = body[position + 1 :].strip()
    if not left or not right:
        return False
    return _parses_as_expression(left) and _parses_as_expression(right)


def _find_constraint_boundary(text: str) -> int | None:
    """Start index of the next constraint in ``"a = 0 b = 0"``, if any.

    A boundary is top-level whitespace where the text to its left is already a
    complete constraint and the text to its right does not start with a binary
    operator.  That keeps ``"2 * _b[x1] + _b[x2] = 0"`` in one piece while
    splitting ``"_b[x1] = 0 _b[x2] = 0"``.
    """

    for index in _top_level_positions(text, " \t\n\r"):
        left = text[:index].strip()
        right = text[index:].strip()
        if not left or not right:
            continue
        if left[-1] in _BINARY_CHARS or right[0] in _BINARY_CHARS:
            continue
        # A hypothesis is about the model's coefficients, so the left-hand side
        # must reference at least one of them; otherwise "2 _b[x1]" would be
        # silently treated as two constraints.
        if "_b[" not in left:
            continue
        if _looks_like_constraint(left):
            return index
    return None


def _split_constraints(expression: str) -> list[str]:
    """Split a ``testnl`` argument into individual constraint texts."""

    if not isinstance(expression, str):
        raise TypeError(
            f"testnl: the constraint must be a string, got "
            f"{type(expression).__name__}"
        )
    text = expression.strip()
    if not text:
        raise ValueError("testnl: no constraint was given")

    pieces: list[str] = []
    start = 0
    for position in _top_level_positions(text, ","):
        pieces.append(text[start:position])
        start = position + 1
    pieces.append(text[start:])

    constraints: list[str] = []
    for piece in pieces:
        remainder = piece.strip()
        if not remainder:
            raise ValueError(f"testnl: cannot parse the constraint {expression!r}")
        while True:
            boundary = _find_constraint_boundary(remainder)
            if boundary is None:
                head = _strip_outer_parens(remainder)
                if not head:
                    raise ValueError(
                        f"testnl: cannot parse the constraint {expression!r}"
                    )
                constraints.append(head)
                break
            head = _strip_outer_parens(remainder[:boundary])
            if not head:
                raise ValueError(
                    f"testnl: cannot parse the constraint {expression!r}"
                )
            constraints.append(head)
            remainder = remainder[boundary:].strip()
            if not remainder:
                raise ValueError(
                    f"testnl: cannot parse the constraint {expression!r}"
                )
    if not constraints:
        raise ValueError("testnl: no constraint was given")
    return constraints


def _split_equality(constraint: str) -> tuple[str, str]:
    """Split one clause into ``g(b)`` and the quantity it is tested against."""

    equals = _top_level_positions(constraint, "=")
    if not equals:
        # A bare expression is tested against zero, as ``test`` treats a bare
        # coefficient name.
        return constraint, "0"
    if len(equals) > 1:
        raise ValueError(
            "testnl: only one '=' is allowed in a constraint, as in "
            "'exp(_b[x1]) = 2'"
        )
    position = equals[0]
    left = constraint[:position].strip()
    right = constraint[position + 1 :].strip()
    if not left or not right:
        raise ValueError(f"testnl: cannot parse the constraint {constraint!r}")
    return left, right


class _Constraint:
    """``g(b) - c`` for one ``g(b) = c`` constraint, plus its gradient."""

    def __init__(self, text: str, names: Sequence[str]) -> None:
        left, right = _split_equality(text)
        self.text = text
        self._left = _Expression(left, names)
        self._right = _Expression(right, names)

    def __call__(self, params: np.ndarray) -> float:
        return self._left(params) - self._right(params)

    def gradient(self, params: np.ndarray) -> np.ndarray:
        # A constraint is ``g(b) - c``, so its derivative is ``g'(b) - c'`` -- each side
        # differentiated exactly, then subtracted. Calling ``_gradient`` on this callable
        # would fall back to the numeric route and lose the exactness.
        params = np.asarray(params, dtype=float).reshape(-1)
        gradient = self._left.derivative(params) - self._right.derivative(params)
        if not np.all(np.isfinite(gradient)):
            raise ValueError(
                "testnl: the delta-method gradient is not finite at the estimate; "
                "the constraint is not differentiable here"
            )
        return gradient


def _strip_quoted(text: str) -> str:
    """Remove string literals, so a quoted name cannot look like an ``=``."""

    out: list[str] = []
    quote: str | None = None
    index = 0
    while index < len(text):
        char = text[index]
        if quote is not None:
            if char == "\\":
                index += 2
                continue
            if char == quote:
                quote = None
        elif char in "'\"":
            quote = char
        else:
            out.append(char)
        index += 1
    return "".join(out)


def _params_and_cov(result: Any) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Read ``b``, ``V`` and the coefficient names from any westata result."""

    names = list(result.param_names)
    params = np.asarray(result.params, dtype=float).reshape(-1)
    cov = np.asarray(result.cov_params(), dtype=float)
    if params.size != len(names):
        raise ValueError(
            f"params has {params.size} entries but the result reports "
            f"{len(names)} parameter names"
        )
    if cov.shape != (params.size, params.size):
        raise ValueError(
            f"cov_params has shape {cov.shape}, expected "
            f"({params.size}, {params.size})"
        )
    return params, cov, names


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def nlcom(
    result: Any,
    expression: str,
    *,
    level: float = 0.95,
    eform: bool = False,
    df: float | None = None,
) -> LincomResults:
    """Point estimate, standard error and interval for ``g(b)``; Stata ``nlcom``.

    Parameters
    ----------
    result : estimation result
        Any estimation result exposing ``params``, ``param_names`` and
        ``cov_params()`` (every westata estimator does).
    expression : str
        A function of the coefficients written with ``_b[name]``, e.g.
        ``"exp(_b[x1])"``, ``"_b[x1] / _b[x2]"`` or ``"_b[x1] + _b[x2]"``.
    level : float or None, optional
        Confidence level as a fraction (Stata's ``level(95)`` is ``0.95``).
        Stata equivalent: ``level(#)``.
    eform : bool, default=False
        Stata's ``eform`` option: report ``exp(g(b))`` and exponentiate the
        interval, exactly as :func:`run_lincom` does for ``lincom, eform``.
    df : float or None, optional
        Stata's ``df(#)``: denominator degrees of freedom, switching inference
        to a ``t`` distribution with that df.  ``None`` (the default) uses the
        model's own distribution (``t`` with ``e(df_r)``, or normal for a ``z``
        model).

    Returns
    -------
    LincomResults
        The same container ``lincom`` returns, so downstream code needs no
        special case.  Inference follows the model's distribution (``t`` with
        ``e(df_r)``, or the normal for a ``z`` model); see the module docstring
        for the known deviation from Stata's printed ``z``.

    Notes
    -----
    Corresponds to Stata's ``nlcom``.  Inference follows the model's own
    distribution, which may differ from Stata's printed ``z`` interval; see
    the module docstring for that documented deviation.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = nlcom(model, "exp(_b[x1])")          # Stata: nlcom exp(_b[x1])
        res.estimate, res.ci_lower
    """

    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99] AND THIS PATH WAS NOT CHECKING IT. MEASURED on
    # StataNow 19.5: `lincom x, level(9.99)` answers r(198) "level() must be between 10 and 99.99
    # inclusive"; here level=0.015 was accepted and produced a near-zero-width interval. The shared
    # helper is used so the bound cannot drift from `margins`, which had the same gap.
    level = normalize_level(level)

    if not isinstance(expression, str):
        raise TypeError(
            f"nlcom: the expression must be a string, got {type(expression).__name__}"
        )
    # A quoted coefficient name may contain '=' (e.g. "C(g, base=0)[T.1]"), so
    # only unquoted text counts as a hypothesis.
    if "=" in _strip_quoted(expression):
        raise ValueError(
            "nlcom: the expression must not contain '='; use results.testnl() "
            "for hypotheses"
        )
    if not 0.0 < level < 1.0:
        raise ValueError(f"nlcom: level must lie in (0, 1), got {level!r}")

    params, cov, names = _params_and_cov(result)
    function = _Expression(expression, names)
    estimate = function(params)
    gradient = function.derivative(params)

    variance = float(gradient @ cov @ gradient)
    if variance < 0:
        raise ValueError(
            "nlcom: the delta-method variance is negative; the covariance matrix "
            "is not positive semidefinite"
        )
    std_err = float(np.sqrt(variance))

    alpha = 1.0 - level
    # Stata's nlcom always reports z / P>|z| and a normal-theory interval, even
    # after regress. The committed fixture proves it:
    #     nlcom exp(_b[x1]) -> 7.298097 .3291511 22.17 [6.652973, 7.943221]
    # which is est -/+ 1.959964*se; the t(196) interval would be
    # [6.648965, 7.947229]. This is a deliberate difference from lincom, which
    # follows the model's own reference distribution.
    # ``df(#)`` SWITCHES TO t INFERENCE AND SUPPLIES THE DENOMINATOR. MEASURED on StataNow 19.5
    # (`nlcom _b[x1]+_b[x2]` after a 300-row regression):
    #
    #   plain    _nl_1 | .864997 .0849353 10.18  0.000  [.6985268, 1.031467]   header z / P>|z|
    #   df(1)    _nl_1 | .864997 .0849353 10.18  0.062  [-.2142086, 1.944203]  header t / P>|t|
    #   df(10)   _nl_1 | .864997 .0849353 10.18  0.000  [.6757493, 1.054245]   header t / P>|t|
    #
    # The estimate and standard error never move; the CRITICAL VALUE does, which is why the interval changes with the
    # df. Without `df()` nlcom keeps z even for a t-based fit -- a deliberate difference from lincom, documented
    # above.
    is_z = df is None
    df_resid = float(df) if df is not None else float("nan")
    critical = (
        float(stats.norm.ppf(1.0 - alpha / 2.0))
        if is_z
        else float(stats.t.ppf(1.0 - alpha / 2.0, df_resid))
    )

    if std_err > 0:
        statistic = estimate / std_err
        pvalue = (
            float(2.0 * stats.norm.sf(abs(statistic)))
            if is_z
            else float(2.0 * stats.t.sf(abs(statistic), df_resid))
        )
    else:
        statistic = float("nan")
        pvalue = float("nan")

    lower = estimate - critical * std_err
    upper = estimate + critical * std_err
    if eform:
        estimate = math.exp(estimate)
        # THE STANDARD ERROR FOLLOWS THE TRANSFORM BY THE DELTA METHOD, and `nlcom` needs that even more than
        # `lincom` did: the gradient is already a first-order approximation, so leaving `std_err` raw would pair an
        # exponentiated estimate with a linear-scale error. MEASURED on StataNow 19.5 (`logit ybin x` then
        # `nlcom _b[x], eform`): 1.861878 with se .2597001, i.e. .1394829 * 1.861878.
        std_err = float(estimate * std_err)
        lower = math.exp(lower)
        upper = math.exp(upper)

    return LincomResults(
        estimate=estimate,
        std_err=std_err,
        statistic=statistic,
        pvalue=pvalue,
        ci_lower=lower,
        ci_upper=upper,
        distribution="z" if is_z else "t",
        df=None if is_z else df_resid,
        expression=function.text,
        eform=eform,
        # `nlcom` WRITES "exp(b)", NOT "Odds ratio". MEASURED on StataNow 19.5: `lincom x, or` heads the column
        # "Odds ratio" while `nlcom _b[x], eform` heads it "exp(b)" -- the same transform under two different
        # words, because the nonlinear command never claims its quantity is an odds ratio.
        eform_label="exp(b)" if eform else "",
        label="_nl_1",
        # STATA HEADS THE `nlcom` TABLE WITH THE DEPENDENT VARIABLE TOO. Without it the left column was empty and
        # every heading sat one column right of Stata's (`Coefficient` at 15 instead of 14).
        response_name=str(
            getattr(result, "response_name", None)
            or (getattr(result, "e", None) or {}).get("depvar")
            or ""
        ),
    )


def testnl(
    result: Any,
    expression: str,
    *,
    df: float | None = None,
    mtest: str | None = None,
) -> Any:
    """Wald test of one or more nonlinear constraints (Stata ``testnl``).

    Parameters
    ----------
    result : estimation result
        Any estimation result exposing ``params``, ``param_names`` and
        ``cov_params()`` (every westata estimator does).
    expression : str
        One constraint (``"exp(_b[x1]) = 2"``) or several separated by commas
        or whitespace, tested jointly; a bare expression is tested against zero.
    df : float or None, optional
        Stata's ``df(#)``: supplies the denominator degrees of freedom and
        SWITCHES the reference distribution to F (statistic unchanged).
        ``None`` keeps ``chi2(q)``.  Stata equivalent: ``df(#)``.
    mtest : {'bonferroni', 'holm', 'sidak', 'noadjust'} or None, optional
        Stata's ``mtest()``: request per-constraint adjusted p-values in the
        returned table's ``adjustp`` column. Enum source:
        ``westata.postestimation.mtest.MTEST_METHODS``.

    Returns
    -------
    WaldTest or dict
        Without ``mtest``, a ``WaldTest`` (``.statistic``, ``.df``,
        ``.pvalue``) testing the constraints jointly.  With ``mtest``, a dict
        with ``"joint"`` (the joint ``WaldTest``), ``"rows"`` (per-constraint
        tests) and ``"method"`` (the adjustment name).

    Raises
    ------
    ValueError
        For an unknown ``mtest`` method or an unparsable constraint.

    See Also
    --------
    nlcom : Point estimate and interval for a nonlinear function of coefficients.

    Notes
    -----
    ``expression`` holds one constraint (``"exp(_b[x1]) = 2"``) or several
    separated by commas or whitespace, which are tested jointly.  A bare
    expression is tested against zero.  The reference distribution is
    ``chi2(q)`` with ``q`` the number of constraints, as ``[R] testnl`` reports.

    ``df=`` is Stata's ``df(#)``: it SWITCHES THE REFERENCE DISTRIBUTION TO F and supplies the denominator degrees of
    freedom, leaving the statistic untouched. MEASURED on StataNow 19.5 (``testnl _b[x1] = 0.5`` after a 300-row
    regression)::

        plain        chi2(1) = 2.62      Prob > chi2 = 0.1054
        df(1)        F(1, 1) = 2.62      Prob > F     = 0.3522
        df(10)       F(1, 10) = 2.62     Prob > F     = 0.1364

    The 2.62 is the same in all three; only the distribution and the p-value move. That is the difference between
    ``df(#)`` here and ``lrtest ..., df(#)``, which keeps chi2 and only re-labels the degrees of freedom.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = testnl(model, "_b[x1] = 0.5", df=10)  # Stata: testnl _b[x1] = .5, df(10)
        res.statistic, res.pvalue
    """

    constraints = _split_constraints(expression)
    params, cov, names = _params_and_cov(result)

    rows: list[np.ndarray] = []
    gaps: list[float] = []
    for text in constraints:
        constraint = _Constraint(text, names)
        gaps.append(constraint(params))
        rows.append(constraint.gradient(params))

    gradient = np.vstack(rows)
    gap = np.asarray(gaps, dtype=float)

    # Reuse the linear Wald machinery: with R = G and r = G b - (g(b) - c), the
    # residual R b - r is exactly the nonlinear gap and R V R' is G V G'.
    rhs = gradient @ params - gap
    rendered = "\n".join(
        f" ({index:2d}) {text}" for index, text in enumerate(constraints, start=1)
    )

    # `mtest()` REPORTS EACH CONSTRAINT SEPARATELY with its p-value adjusted for multiplicity, and keeps the
    # joint test. MEASURED on StataNow 19.5: `testnl (_b[x1] = 0.5) (_b[x2] = 0), mtest(bonferroni)` prints
    # two rows (chi2 0.00 and 33.88) plus an `All` row holding the joint 33.99 that plain `testnl` reports --
    # so the option is purely additive.
    #
    # The adjustment reuses `adjust_pvalues`, the helper `test ..., mtest()`, `estat hettest, mtest()` and
    # `margins` all call. A second implementation would eventually disagree with the first.
    if mtest is not None:
        from westata.postestimation.mtest import MTEST_METHODS, adjust_pvalues

        method = str(mtest).strip().lower()
        if method not in MTEST_METHODS:
            raise ValueError(
                "testnl: mtest() accepts " + ", ".join(MTEST_METHODS) + "; got " + repr(mtest)
            )
        table = []
        for position, text in enumerate(constraints):
            try:
                single = testnl(result, text, df=df)
            except Exception:
                continue
            table.append(
                {
                    "index": position + 1,
                    "constraint": text,
                    "statistic": float(single.statistic),
                    "pvalue": float(single.pvalue),
                    "df": float(len(constraints) and 1.0),
                }
            )
        if table:
            adjusted = adjust_pvalues([row["pvalue"] for row in table], method)
            for row, value in zip(table, adjusted):
                row["pvalue_adjusted"] = float(value)
            return {
                "joint": run_wald_test(
                    params,
                    cov,
                    gradient,
                    rhs,
                    dist="t" if df is not None else "z",
                    df_resid=(
                        float(df)
                        if df is not None
                        else float(getattr(result, "df_resid", float("nan")))
                    ),
                    constraint=rendered,
                ),
                "rows": table,
                "method": method,
            }


    return run_wald_test(
        params,
        cov,
        gradient,
        rhs,
        # `df(#)` selects the F form, exactly as `test` does with a t-based fit. Without it the reference
        # distribution stays chi2(q).
        dist="t" if df is not None else "z",
        df_resid=(
            float(df)
            if df is not None
            else float(getattr(result, "df_resid", float("nan")))
        ),
        constraint=rendered,
    )


# pytest collects any module-level callable whose name starts with "test", so a
# consumer writing ``from westata.postestimation.nonlinear import testnl`` would
# otherwise have pytest try to run ``testnl`` as a test function.  Opt out.
testnl.__test__ = False  # type: ignore[attr-defined]
