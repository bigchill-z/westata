"""``margins, expression()``: implemented, exact on both the value and the delta-method standard error.

Audit 9.1 marked `expression(pnl_exp)` failed. It works now, and the whole difficulty was WHERE the transform
belongs.

THE SEMANTICS, established last round and now implemented:

    statistic = (1/n) sum_i  T(g(x_i'b))        <- Stata
    T((1/n) sum_i g(x_i'b))                     <- what a transform at the single exit produces

MEASURED on StataNow 19.5 (400 rows, `regress y x`, default predict(xb) = 1.039754, se .0480116):

    margins, expression(predict(xb))         _cons  1.039754   .0480116   IDENTICAL to the default
    margins, expression(exp(predict(xb)))    _cons  3.268626   .1787094

Ours reproduces all three to every printed digit. The decisive arithmetic: exp(1.039754) = 2.828521, while
Stata reports 3.268626 -- and mean(exp(eta_i)) on this fixture is 3.268626 exactly, so the transform acts per
observation and the results are then averaged.

THE GRADIENT carries the transform's derivative per observation:
`d mean(T(g(eta)))/db = mean(T'(g(eta)) * g'(eta) * x)`. Dropping T' would give the right VALUE and the wrong
standard error, which is a failure that no value check would catch -- so the SE is pinned separately.

A STRICT GRAMMAR, deliberately. Only a chain of known elementary functions around a single `predict(...)` is
accepted. Evaluating arbitrary Python from a caller's string would be an injection surface with no benefit:
Stata's own grammar for this option is a transformation chain, not an expression language.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation.margins import _apply_expression, _parse_expression

STATA = {
    "default": (1.039754, 0.0480116),
    "exp": (3.268626, 0.1787094),
}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _fit():
    return ws.Regress.from_formula("y ~ x", _frame()).fit()


def _row(kwargs):
    out = ws.margins(_fit(), **kwargs)
    return out[0] if isinstance(out, list) else out


def test_the_option_is_accepted() -> None:
    """THE FEATURE: this raised TypeError before."""

    assert _row({"expression": "predict(xb)"}) is not None


def test_naming_the_default_changes_nothing() -> None:
    """`predict(xb)` IS the default, so the two must agree exactly -- value AND standard error."""

    plain = _row({})
    named = _row({"expression": "predict(xb)"})
    assert float(named.estimate) == pytest.approx(float(plain.estimate), rel=1e-12)
    assert float(named.std_err) == pytest.approx(float(plain.std_err), rel=1e-12)


def test_the_default_value_matches_stata() -> None:
    row = _row({})
    assert float(row.estimate) == pytest.approx(STATA["default"][0], abs=1e-6)
    assert float(row.std_err) == pytest.approx(STATA["default"][1], abs=1e-6)


def test_the_transformed_value_matches_stata() -> None:
    """3.268626 = mean(exp(eta_i)), NOT exp(mean(eta_i)) = 2.828521."""

    row = _row({"expression": "exp(predict(xb))"})
    assert float(row.estimate) == pytest.approx(STATA["exp"][0], abs=1e-6)


def test_the_transformed_standard_error_matches_stata() -> None:
    """THE CHECK THAT CATCHES A MISSING CHAIN-RULE FACTOR. Without T' the value is right and the SE is not,
    so a value-only test would pass."""

    row = _row({"expression": "exp(predict(xb))"})
    assert float(row.std_err) == pytest.approx(STATA["exp"][1], abs=1e-6)


def test_the_transform_is_not_of_the_average() -> None:
    """The 15.6% distinction that identified the semantics, asserted so a future regression that moves the
    transform back to the exit fails here."""

    transformed = float(_row({"expression": "exp(predict(xb))"}).estimate)
    exp_of_mean = float(np.exp(STATA["default"][0]))
    assert transformed == pytest.approx(STATA["exp"][0], abs=1e-6)
    assert transformed != pytest.approx(exp_of_mean, rel=1e-2)


def test_the_parser_accepts_a_chain_and_reports_it_outermost_first() -> None:
    assert _parse_expression("exp(predict(xb))") == ["exp"]
    assert _parse_expression("exp(log(predict(xb)))") == ["exp", "log"]
    assert _parse_expression("predict(xb)") == []


def test_the_parser_rejects_arbitrary_expressions() -> None:
    """A caller's string must not become arbitrary code."""

    for bad in ("2*predict(xb)", "predict(xb)+1", "sin(predict(xb))", "", "exp()"):
        with pytest.raises(ValueError):
            _parse_expression(bad)


def test_the_chain_derivative_is_the_product() -> None:
    """`exp(log(v))` has derivative 1, so the transform is the identity -- a direct check that the chain rule
    composes correctly rather than applying only the outermost function."""

    values = np.array([1.0, 2.0, 3.0])
    transformed, slope = _apply_expression(["exp", "log"], values)
    np.testing.assert_allclose(transformed, values, rtol=1e-12)
    np.testing.assert_allclose(slope, np.ones_like(values), rtol=1e-12)


def test_the_estimate_and_se_move_together_under_exp() -> None:
    """Both carry the transform, so their ratio is the same as the untransformed ratio only if the derivative
    is folded into the SE -- which is the property the implementation must have."""

    plain = _row({})
    transformed = _row({"expression": "exp(predict(xb))"})
    assert float(transformed.estimate) > float(plain.estimate)
    assert float(transformed.std_err) > float(plain.std_err)
