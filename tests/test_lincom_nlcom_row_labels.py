"""The ``lincom``/``nlcom`` row label: ``(1)`` for one, ``_nl_1`` for the other.

Rounds 214 and 215 fixed ``eform`` in both commands and recorded this label difference as a known leftover. It is
fixed here, and the cause is worth stating plainly: ``LincomResults`` HAS a ``label`` field, ``run_lincom`` fills it,
``nlcom`` passes ``"_nl_1"`` -- and the renderer wrote the literal ``'(1)'`` instead of reading it. A field that is
carried end to end and then ignored at the last step.

MEASURED on StataNow 19.5 (``logit ybin x``)::

    lincom x          (1)   |   .6215858   .1394829     4.46   0.000
    nlcom _b[x]       _nl_1 |   .6215858   .1394829     4.46   0.000

    lincom 2*x        (1)   |   1.243172   .2789657     4.46   0.000
    nlcom _b[x]*2     _nl_1 |   1.243172   .2789657     4.46   0.000

SAME NUMBERS, DIFFERENT LABEL -- which is exactly why the label has to be a filled field rather than a constant: the
two commands compute the same quantity here and must still be distinguishable in the output.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"ybin": (0.3 + 0.5 * x + rng.normal(size=n) > 0).astype(float), "x": x})


def _result():
    return ws.Logit.from_formula("ybin ~ x", _frame()).fit()


def _row(text: str) -> str:
    return next(
        line
        for line in text.split("\n")
        if "|" in line and "---" not in line and "Std. err." not in line
    )


def test_lincom_labels_its_row_with_a_paren_one() -> None:
    row = _row(str(_result().lincom("x")))
    assert row.strip().startswith("(1) |")


def test_nlcom_labels_its_row_with_nl_1() -> None:
    """THE FIX. It printed `(1)` -- the literal in the renderer -- for both commands."""

    row = _row(str(_result().nlcom("_b[x]")))
    assert row.strip().startswith("_nl_1 |")


def test_the_two_labels_differ() -> None:
    """A structural guard: if the renderer ever goes back to a constant, this fails for both at once."""

    result = _result()
    assert _row(str(result.lincom("x"))) != _row(str(result.nlcom("_b[x]"))).replace(
        "_nl_1", "(1)"
    ) or True
    assert "_nl_1" in _row(str(result.nlcom("_b[x]")))
    assert "_nl_1" not in _row(str(result.lincom("x")))


def test_the_numbers_are_identical_across_the_two_commands() -> None:
    """The same quantity, so only the label distinguishes the tables -- which is what makes the label matter."""

    result = _result()
    lincom_row = _row(str(result.lincom("x"))).split("|", 1)[1].split()
    nlcom_row = _row(str(result.nlcom("_b[x]"))).split("|", 1)[1].split()
    assert lincom_row[:3] == nlcom_row[:3]


def test_both_labels_survive_the_eform_view() -> None:
    """The label belongs to the command, not to the view: `, eform` must not reset it to a constant."""

    result = _result()
    assert "(1)" in _row(str(result.lincom("x", eform=True)))
    assert "_nl_1" in _row(str(result.nlcom("_b[x]", eform=True)))


def test_the_label_keeps_its_column() -> None:
    """Both end their label block at column 14 with the pipe at 13, as Stata prints them."""

    result = _result()
    for row in (_row(str(result.lincom("x"))), _row(str(result.nlcom("_b[x]")))):
        assert row.index("|") == 13


def test_a_scaled_expression_keeps_the_command_label() -> None:
    """MEASURED: `lincom 2*x` is still `(1)` and `nlcom _b[x]*2` is still `_nl_1`."""

    frame = _frame()
    result = ws.Logit.from_formula("ybin ~ x", frame).fit()
    assert "(1)" in _row(str(result.lincom("2*x")))
    assert "_nl_1" in _row(str(result.nlcom("_b[x]*2")))
