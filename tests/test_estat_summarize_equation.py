"""``estat summarize, equation``: group the rows by the equation each variable belongs to.

Section 9.6 listed ``equation`` as missing. MEASURED on StataNow 19.5 (``regress y1 x1 x2`` then
``estat summarize, equation``)::

      Estimation sample regress                Number of obs =        300

      -------------------------------------------------------------------
          Variable |         Mean      Std. dev.         Min          Max
      -------------+-----------------------------------------------------
      depvar       |
                y1 |     .9978571      1.067807    -1.662401     4.314024
      -------------+-----------------------------------------------------
      _            |
                x1 |       .01776      .9445452    -2.663783     2.838738
                x2 |     .0110642      1.018302    -2.314313     3.063236
      -------------------------------------------------------------------

Two headings, ``depvar`` for the response and ``_`` for the regressors, with a ``-------------+---`` rule between
groups. The rule is the SAME one the column header uses, and the heading is right-aligned in 14 like a variable name
followed by `` |``.

WITHOUT THE OPTION THE TABLE IS FLAT -- an earlier round found the failure shape of an option accepted and ignored
(``estat gof, group()``), so the test asserts the unmodified output still has no headings.

``group`` IS A DIFFERENT OPTION and is not implemented: ``estat summarize, group`` returns r(198) "option group
incorrectly specified" because it needs a weight or cluster context this function does not receive. Refusing is
correct rather than inventing a grouping.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 5501, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "x1": x1, "x2": x2})


def _summary(**kwargs) -> str:
    frame = _frame()
    result = ws.Regress.from_formula("y1 ~ x1 + x2", frame).fit()
    return str(ws.estat_summarize(result, data=frame, **kwargs))


def test_estat_summarize_accepts_equation() -> None:
    """THE FEATURE: `equation=` did not exist."""

    text = _summary(equation=True)
    assert "depvar" in text


def test_the_two_headings_match_stata() -> None:
    """The heading is right-aligned in the same 14-wide field the variable names use, then " |".

    MEASURED from Stata: `      depvar       |` has `depvar` starting at column 7, i.e. eight spaces then the name
    then seven spaces then the pipe. Selecting by the stripped text rather than a fixed indent keeps this test
    about the STRUCTURE.
    """

    lines = _summary(equation=True).split("\n")
    headings = [line for line in lines if line.rstrip().endswith(" |")]
    stripped = [line.strip().rstrip("|").strip() for line in headings]
    assert stripped == ["depvar", "_"]
    # And each is right-aligned so that the pipe lands in the same column as the header's.
    assert len({line.index("|") for line in headings}) == 1


def test_the_response_is_under_depvar_and_the_regressors_under_underscore() -> None:
    """Position matters: the heading must precede ITS rows, not be collected at the top."""

    text = _summary(equation=True)
    lines = text.split("\n")
    depvar_at = next(i for i, line in enumerate(lines) if "depvar" in line)
    response_at = next(i for i, line in enumerate(lines) if line.strip().startswith("y1 |"))
    underscore_at = next(
        i for i, line in enumerate(lines) if line.rstrip().endswith("_ |")
    )
    x1_at = next(i for i, line in enumerate(lines) if line.strip().startswith("x1 |"))
    assert depvar_at < response_at < underscore_at < x1_at


def test_a_rule_separates_the_groups() -> None:
    """Stata prints the same 13+53 dash rule it uses under the column header."""

    text = _summary(equation=True)
    separator = "  " + "-" * 13 + "+" + "-" * 53
    assert text.count(separator) == 2  # once under the header, once between groups


def test_without_the_option_the_table_is_flat() -> None:
    """Guard against the option being accepted and ignored: the default output must have no headings."""

    text = _summary()
    assert "depvar" not in text
    assert "Estimation sample regress" in text


def test_the_statistics_are_unchanged_by_the_option() -> None:
    """Grouping is presentation only -- every number must be identical to the flat table."""

    flat = _summary()
    grouped = _summary(equation=True)
    for token in (".9978571", "1.067807", ".01776", ".9445452", "1.018302"):
        assert token in flat
        assert token in grouped


def test_the_row_order_follows_the_table() -> None:
    """The response comes first because the table does, not because the renderer sorts."""

    grouped = _summary(equation=True)
    assert grouped.index(".9978571") < grouped.index(".01776")


def test_labels_and_equation_compose() -> None:
    """Both are display options; enabling one must not disable the other."""

    text = _summary(equation=True, labels={"y1": "Outcome"})
    assert "depvar" in text
    assert "Outcome" in text


def test_str_and_repr_do_not_conflict() -> None:
    """A small guard: the new slot must not have broken the object's repr."""

    frame = _frame()
    result = ws.Regress.from_formula("y1 ~ x1 + x2", frame).fit()
    summary = ws.estat_summarize(result, data=frame, equation=True)
    assert "SummarizeResults" in repr(summary)
    assert isinstance(str(summary), str)
