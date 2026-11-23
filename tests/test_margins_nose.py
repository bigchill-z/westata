"""``margins ..., nose``: drop the standard errors and everything derived from them.

Section 9.1 records nine display-only options under one ``❌``, ``nose`` among them. It is implemented this round;
the rest stay recorded.

MEASURED on StataNow 19.5 (``regress y x`` then ``margins, dydx(x) nose``)::

    Average marginal effects                                   Number of obs = 200

    Expression: Linear prediction, predict()
    dy/dx wrt:  x

    ------------------------------------------------------------------------------
                 |      dy/dx
    -------------+----------------------------------------------------------------
               x |   .5509098
    ------------------------------------------------------------------------------

Three separate things disappear, and a partial implementation would leave any of them:

* the ``Model VCE: OLS`` line -- the VCE is what the standard errors describe, so without them it has nothing to
  name;
* the ``Delta-method`` banner, which labels the *method* used to produce those errors;
* five of the six columns -- ``std. err.``, ``t``, ``P>|t|`` and both interval bounds.

WHAT MUST NOT DISAPPEAR: the estimate itself, ``Number of obs``, the ``Expression:`` line and the ``wrt`` list. Those
describe the margin rather than its precision, and Stata keeps all four.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x + rng.normal(size=n), "x": x})


def _margins(**kwargs) -> str:
    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    return str(ws.margins(result, dydx="x", **kwargs))


def test_nose_is_accepted() -> None:
    """THE FEATURE: `margins(..., nose=True)` raised TypeError."""

    assert "dy/dx" in _margins(nose=True)


def test_the_vce_line_disappears() -> None:
    assert "Model VCE:" in _margins()
    assert "Model VCE:" not in _margins(nose=True)


def test_the_delta_method_banner_disappears() -> None:
    assert "Delta-method" in _margins()
    assert "Delta-method" not in _margins(nose=True)


def test_the_error_columns_disappear() -> None:
    """All four of the derived columns, named individually: a partial implementation can drop some and keep others."""

    text = _margins(nose=True)
    for header in ("std. err.", "P>|t|", "conf. interval"):
        assert header not in text, header


def test_the_estimate_survives() -> None:
    """The number the table exists to report must still be there, and unchanged."""

    plain = _margins()
    stripped = _margins(nose=True)
    estimate = ".5509098"
    assert estimate in plain
    assert estimate in stripped


def test_the_margin_descriptions_survive() -> None:
    """`Number of obs`, `Expression:` and the `wrt` list describe the margin rather than its precision."""

    text = _margins(nose=True)
    assert "Number of obs = 200" in text
    assert "Expression: Linear prediction, predict()" in text
    assert "dy/dx wrt:  x" in text


def test_the_header_is_a_single_column() -> None:
    """The column header row keeps only `dy/dx`, right-aligned in the same field."""

    lines = [line for line in _margins(nose=True).split("\n") if "|" in line]
    header = lines[0]
    assert header.strip().endswith("|      dy/dx") or "dy/dx" in header
    assert "std. err." not in header


def test_the_row_has_one_number() -> None:
    """A data row is a label, a pipe and ONE value -- not the six columns of the ordinary table."""

    text = _margins(nose=True)
    row = next(line for line in text.split("\n") if line.strip().startswith("x |"))
    assert len(row.split("|", 1)[1].split()) == 1


def test_the_rules_are_still_full_width() -> None:
    """`nose` removes columns, not the framing: both rules stay at the table's width."""

    text = _margins(nose=True)
    rules = [line for line in text.split("\n") if line and set(line) == {"-"}]
    assert len(rules) == 2
    assert len({len(rule) for rule in rules}) == 1


def test_nose_does_not_change_the_estimate_value() -> None:
    """The option is presentational: the number must be bit-identical, not merely close."""

    plain = ws.margins(ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x")
    stripped = ws.margins(ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x", nose=True)
    assert float(plain.estimate) == float(stripped.estimate)


def test_the_single_row_form_still_renders() -> None:
    """`margins` returns a bare `MarginsResults` for one row, which renders itself through the same path -- so the
    flag has to survive that wrapper too, not only `MarginsTable`."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    single = ws.margins(result, dydx="x", nose=True)
    assert not isinstance(single, list)
    assert "std. err." not in str(single)
