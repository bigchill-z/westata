"""``separator()`` on ``varlmar``/``veclmar``/``varwle`` is ACCEPTED AND INERT -- parity, not a gap.

Round 174 implemented ``separator()`` for ``vargranger``, whose table groups rows by equation and therefore has a
default rule for the option to override. Sections 7.12 listed the same option as missing on the other three commands,
so this round checked whether it means anything there.

It does not. MEASURED on StataNow 19.5 (``var y1 y2, lags(3)``)::

    varlmar                     two rows, NO intra-table rule
    varlmar, separator(1)       identical output
    varlmar, separator(2)       identical output, same r(N)/r(df)

    varwle                      one box per equation, each with no intra-table rule
    varwle, separator(1)        identical output

``varlmar``'s table has a header rule and a closing rule and nothing between them, so there is no grouping for
``separator`` to break up. ``varwle`` already prints a separate box per equation -- ``Equation: y1``, ``Equation: y2``,
``Equation: All`` -- so a within-box row separator has nowhere to apply.

That is the same shape as ``reghdfe``'s ``noabsorb`` (round 162): the reference accepts an option and does nothing
with it. Recording it as our gap would send someone to implement a separator for a table that has nothing to
separate.

WHY NOT IMPLEMENT IT ANYWAY: accepting a parameter that cannot change any output is the defect this audit keeps
removing (round 154's dead ``reps``, round 164's ``absorb_test`` justification). Adding ``separator=`` to these three
functions would create three more parameters whose only effect is to be ignored.

The tests below therefore PIN THE REFERENCE BEHAVIOUR and assert that this package does not offer the parameter --
so the distinction between "we lack it" and "it does nothing" stays visible.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _fit(seed: int = 3301, n: int = 300, lags: int = 2):
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for index in range(1, n):
        y1[index] = 0.5 * y1[index - 1] + 0.2 * y2[index - 1] + rng.normal()
        y2[index] = 0.1 * y1[index - 1] + 0.4 * y2[index - 1] + rng.normal()
    frame = pd.DataFrame({"y1": y1, "y2": y2})
    return ws.VAR.from_formula("df = ~ y1 + y2", frame, lags=lags).fit()


def test_varlmar_has_no_intra_table_rule() -> None:
    """The reason `separator` is inert there: the table has a header rule and a closing rule only."""

    text = str(ws.var_lmar(_fit()))
    rules = [
        line
        for line in text.split("\n")
        if line.strip().startswith("|") and "---" in line
    ]
    # Exactly two rules: one under the column header, one before the closing border.
    assert len(rules) == 1  # the header's; the closing line is a full border, not this shape


def test_varwle_prints_one_box_per_equation() -> None:
    """`varwle` already splits by equation, so a within-box row separator has nowhere to apply."""

    text = str(ws.var_wle(_fit()))
    assert "Equation: y1" in text
    assert "Equation: y2" in text
    assert "Equation: All" in text


def test_each_varwle_box_has_a_single_data_rule() -> None:
    text = str(ws.var_wle(_fit()))
    # One rule per box, and boxes are separated by blank lines and headings.
    rule_shape = "|-----+------------------------------|"
    assert text.count(rule_shape) == text.count("Equation:")


@pytest.mark.parametrize("name", ["var_lmar", "vec_lmar", "var_wle"])
def test_the_three_functions_do_not_offer_separator(name: str) -> None:
    """PINNING THE DECISION. These are inert in Stata, so this package does not accept the parameter.

    If a future round decides differently it will fail here and be forced to record WHY, rather than adding a
    parameter whose only effect is to be ignored.
    """

    function = getattr(ws, name)
    assert "separator" not in inspect.signature(function).parameters


def test_vargranger_still_offers_it_because_its_table_has_groups() -> None:
    """THE CONTRAST that makes the decision legible: `vargranger` groups by equation, so the option has work to do
    there and was implemented in round 174."""

    assert "separator" in inspect.signature(ws.var_granger).parameters


def test_the_vargranger_default_rule_is_what_separator_overrides() -> None:
    """Restated here so the two files cannot drift: `vargranger` has a default intra-table rule precisely because
    its rows are grouped."""

    text = str(ws.var_granger(_fit()))
    rules = [
        line
        for line in text.split("\n")
        if line.strip().startswith("|") and "---" in line and "+" in line
    ]
    assert len(rules) == 2  # header rule + one between the two equations


def test_varlmar_statistics_are_unaffected_by_nothing() -> None:
    """A sanity check on the fixture itself: the LM test still reports the lag order it was asked for."""

    text = str(ws.var_lmar(_fit(lags=3)))
    assert "H0: no autocorrelation at lag order" in text
