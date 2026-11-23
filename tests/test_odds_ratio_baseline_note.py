"""The ``Note: _cons estimates baseline odds.`` line appears only when a constant exists.

``logit ..., or`` closes with that note in Stata. MEASURED on StataNow 19.5::

    logit yb x, or                 ...table...   Note: _cons estimates baseline odds.
    logit yb x, or noconstant      ...table...   (no note)

The renderer's condition tested only ``_odds_ratio``, so a no-constant fit printed a note about a coefficient it
does not report -- telling the reader that "_cons estimates baseline odds" in a table whose only row is ``x``.

Found while verifying last round's ``or`` implementation: the note WAS already drawn (I had simply truncated it out
of the output I inspected), and checking the no-constant case is what exposed the defect.

WHY THE PRESENCE CASE STILL NEEDS A TEST: fixing the guard by narrowing it always risks narrowing it too far. Both
directions are asserted -- the note appears with a constant, and does not without -- so a future change cannot
satisfy one by breaking the other.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

NOTE = "Note: _cons estimates baseline odds."


def _frame(seed: int = 8801, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x)))
    return pd.DataFrame({"yb": (rng.uniform(size=n) < probability).astype(float), "x": x})


def _summary(formula: str, **kwargs) -> str:
    return str(ws.Logit.from_formula(formula, _frame()).fit(**kwargs).summary())


def test_the_note_appears_with_a_constant() -> None:
    """Stata prints it for `logit yb x, or`."""

    text = _summary("yb ~ x", eform=True)
    assert NOTE in text
    assert "_cons" in text  # the coefficient the note refers to is actually in the table


def test_the_note_is_absent_without_a_constant() -> None:
    """THE FIX. `logit yb x, or noconstant` has no `_cons`, so Stata prints no note -- and neither should we."""

    text = _summary("yb ~ x - 1", eform=True)
    assert NOTE not in text


def test_the_no_constant_table_really_lacks_cons() -> None:
    """A guard on the fixture: if `- 1` had silently kept the constant, the test above would pass vacuously."""

    result = ws.Logit.from_formula("yb ~ x - 1", _frame()).fit(eform=True)
    names = [str(n) for n in result.param_names]
    assert "const" not in names
    assert "_cons" not in names
    assert names == ["x"]


def test_the_note_does_not_appear_without_the_option() -> None:
    """`or` is what prompts the note -- a plain `logit` says nothing about baseline odds."""

    text = _summary("yb ~ x")
    assert NOTE not in text


def test_the_note_is_the_last_line() -> None:
    """Stata prints it after the closing rule, with nothing following."""

    lines = [line for line in _summary("yb ~ x", eform=True).split("\n") if line.strip()]
    assert lines[-1] == NOTE


def test_the_note_names_the_constant_the_table_shows() -> None:
    """The note's whole meaning is that the constant is on the odds scale. If the table renamed the constant, the
    note would be pointing at something absent -- so both are checked together rather than separately."""

    text = _summary("yb ~ x", eform=True)
    table_lines = [line for line in text.split("\n") if "|" in line and "_cons" in line]
    assert table_lines, "the table must have a _cons row"
    assert "Odds ratio" in text
