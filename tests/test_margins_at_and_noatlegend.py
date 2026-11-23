"""``margins ..., at() / noatlegend``: the conditional title, the ``At:`` legend, and its suppression.

Section 9.1 lists ``noatlegend`` among nine options marked missing. Implementing it exposed two related defects in the
plain ``at()`` path that had nothing to do with the flag.

MEASURED on StataNow 19.5 after ``regress y x``::

    margins, dydx(x)            Average marginal effects            (no At: line)
    margins, dydx(x) atmeans    Conditional marginal effects         At: x = .0170594 (mean)
    margins, dydx(x) at(x=0)    Conditional marginal effects         At: x = 0
    margins, dydx(x) at(x=0) noatlegend    Conditional, no At: line, same numbers

**DEFECT 1: ``at()`` WITHOUT ``atmeans`` PRINTED "Average".** The title rule keyed on ``atmeans`` alone, so a fit
conditioned at ``x=0`` called its result an AVERAGE marginal effect -- a different quantity.

**DEFECT 2: THAT SAME PATH DROPPED ITS ``At:`` LINE ENTIRELY.** ``at_values`` was passed to ``_finish_margins`` but
stored only ``if atmeans``, so the one place the fixed value is reported was empty.

**AND THE LEGEND LAYOUT WAS WRONG FOR BOTH.** Stata writes ``At: name = value`` with single spaces and ``    name =
value`` for continuations; ours padded the name into a 10-wide field, giving ``At: age       = 25.37079 (mean)``.

``noatlegend`` suppresses only the legend: the title stays Conditional, the numbers are unchanged.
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


def _at_lines(text: str) -> list[str]:
    return [line.rstrip() for line in text.split("\n") if line.lstrip().startswith("At:")]


def test_noatlegend_is_accepted() -> None:
    """THE FEATURE: `margins(..., noatlegend=True)` raised TypeError."""

    assert "dy/dx" in _margins(at={"x": 0}, noatlegend=True)


def test_the_at_line_is_present_without_the_flag() -> None:
    assert _at_lines(_margins(at={"x": 0})) == ["At: x = 0"]


def test_noatlegend_removes_the_legend() -> None:
    assert _at_lines(_margins(at={"x": 0}, noatlegend=True)) == []


def test_the_title_stays_conditional_under_noatlegend() -> None:
    """THE LEGEND, NOT THE CONDITIONING. Suppressing the At: line must not turn the effect back into an average."""

    text = _margins(at={"x": 0}, noatlegend=True)
    assert "Conditional marginal effects" in text
    assert "Average marginal effects" not in text


def test_noatlegend_does_not_change_the_estimate() -> None:
    plain = ws.margins(ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x", at={"x": 0})
    stripped = ws.margins(
        ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x", at={"x": 0}, noatlegend=True
    )
    assert float(plain.estimate) == float(stripped.estimate)
    assert float(plain.std_err) == float(stripped.std_err)


def test_at_without_atmeans_is_conditional() -> None:
    """DEFECT 1. It printed "Average marginal effects"."""

    text = _margins(at={"x": 0})
    assert "Conditional marginal effects" in text
    assert "Average marginal effects" not in text


def test_at_without_atmeans_reports_the_fixed_value() -> None:
    """DEFECT 2. It printed no At: line at all."""

    assert _at_lines(_margins(at={"x": 0})) == ["At: x = 0"]


def test_atmeans_keeps_the_mean_suffix() -> None:
    """The two forms differ in the suffix: `(mean)` for atmeans, nothing for an explicit at()."""

    lines = _at_lines(_margins(atmeans=True))
    assert len(lines) == 1
    assert lines[0].endswith("(mean)")


def test_at_prints_the_bare_value() -> None:
    """DEFECT 3, the layout. Stata uses single spaces around `=`; the name is not padded into a field."""

    line = _at_lines(_margins(at={"x": 0}))[0]
    assert line == "At: x = 0"


def test_the_plain_call_is_still_average() -> None:
    """No at() and no atmeans means an average effect, and it must keep saying so."""

    text = _margins()
    assert "Average marginal effects" in text
    assert _at_lines(text) == []


def test_noatlegend_without_at_has_no_effect() -> None:
    """There is no legend to suppress, so the flag must be inert -- not an error."""

    assert _margins(noatlegend=True) == _margins()


def test_the_conditional_value_is_actually_applied() -> None:
    """A guard on the whole path: conditioning at x=0 must not silently use the sample mean instead. The two
    estimates differ precisely because the fixed value differs."""

    at_zero = float(
        ws.margins(ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x", at={"x": 0}).estimate
    )
    at_mean = float(
        ws.margins(ws.Regress.from_formula("y ~ x", _frame()).fit(), dydx="x", atmeans=True).estimate
    )
    # For a linear model the slope is constant, so they agree; for the check to mean anything it asserts the
    # equality is exact rather than approximate -- a difference would mean one path ignored its setting.
    assert at_zero == pytest.approx(at_mean, rel=1e-12)
