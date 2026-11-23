"""``estat ic ..., aiccorrected / aicconsistent / all``: three MORE tables, not one table with a swapped column.

Section 9.5 recorded these three display switches as missing while noting the values themselves were already computed.
That framing was slightly wrong: each switch prints a DIFFERENT TABLE, so this is more than a formatting flag.

MEASURED on StataNow 19.5 (``regress y x1 x2``, n = 200, df = 3)::

    estat ic
    Akaike's information criterion and Bayesian information criterion
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
           . |        200   -297.998  -269.3832       3   544.7665   554.6614
    Note: BIC uses N = number of observations. See [R] IC note.

    estat ic, aiccorrected
    Corrected Akaike's information criterion and Bayesian information criterion
       Model |          N   ll(null)  ll(model)      df       AICc        BIC
           . |        200   -297.998  -269.3832       3   544.8889   554.6614
    Note: AICc and BIC use N = number of observations. See [R] IC note.

    estat ic, aicconsistent
    Consistent Akaike's information criterion and Bayesian information criterion
       ...       CAIC        BIC
           . |  ...   557.6614   554.6614
    Note: CAIC and BIC use N = number of observations. See [R] IC note.

    estat ic, all        -- a WIDE four-column table plus a Legend block, and its note comes FIRST

WHAT CHANGES BESIDES THE NUMBERS: the title word ("Corrected"/"Consistent"), which criterion label sits in the
seventh column, the wording of the closing note, and -- for `all` -- the table's whole shape together with a four-line
legend. A "flag that swaps a column" implementation would get the arithmetic right and the document wrong.

``estat_ic.sthlp:76``: "Only one of ``aiccorrected``, ``aicconsistent``, or ``all`` is allowed".
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `regress y x1 x2` on 200 rows.
STATA = {"n": 200, "ll_null": -297.998, "ll_model": -269.3832, "df": 3,
          "aic": 544.7665, "bic": 554.6614, "aicc": 544.8889, "caic": 557.6614}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n), "x1": x1, "x2": x2})


def _result():
    return ws.Regress.from_formula("y ~ x1 + x2", _frame()).fit()


def _text(**kwargs) -> str:
    return str(ws.estat_ic(_result(), **kwargs))


def test_the_values_are_the_same_in_every_mode() -> None:
    """A guard on the fixture: all four criteria are computed regardless of which one is printed."""

    ic = ws.estat_ic(_result())
    assert ic.n == STATA["n"]
    assert ic.aic == pytest.approx(STATA["aic"], rel=1e-6)
    assert ic.bic == pytest.approx(STATA["bic"], rel=1e-6)
    assert ic.aicc == pytest.approx(STATA["aicc"], rel=1e-6)
    assert ic.caic == pytest.approx(STATA["caic"], rel=1e-6)


def test_the_default_table_is_unchanged() -> None:
    text = _text()
    assert "Akaike's information criterion and Bayesian information criterion" in text
    assert "544.7665" in text
    assert "554.6614" in text
    assert "AICc" not in text
    assert "CAIC" not in text


def test_aiccorrected_prints_a_different_table() -> None:
    text = _text(aiccorrected=True)
    assert "Corrected Akaike's information criterion" in text
    assert "AICc" in text
    assert "544.8889" in text
    # The AIC column must be gone: this table shows AICc, not both.
    assert "544.7665" not in text


def test_aicconsistent_prints_caic() -> None:
    text = _text(aicconsistent=True)
    assert "Consistent Akaike's information criterion" in text
    assert "CAIC" in text
    assert "557.6614" in text
    assert "544.7665" not in text


def test_the_notes_name_the_criterion_shown() -> None:
    """The closing note is not boilerplate: it says "BIC", "AICc and BIC" or "CAIC and BIC" depending on the mode."""

    assert "Note: BIC uses N" in _text()
    assert "Note: AICc and BIC use N" in _text(aiccorrected=True)
    assert "Note: CAIC and BIC use N" in _text(aicconsistent=True)


def test_all_prints_four_columns_and_a_legend() -> None:
    text = _text(all=True)
    for value in ("544.7665", "554.6614", "544.8889", "557.6614"):
        assert value in text, value
    assert "Legend: AIC is Akaike's information criterion." in text
    assert "        CAIC is consistent Akaike's information criterion." in text


def test_all_puts_its_note_before_the_table() -> None:
    """Uniquely among the four modes, `all` leads with the note rather than closing with it."""

    lines = _text(all=True).split("\n")
    note_at = next(i for i, line in enumerate(lines) if line.startswith("Note:"))
    rule_at = next(i for i, line in enumerate(lines) if line and set(line) == {"-"})
    assert note_at < rule_at


def test_two_switches_together_are_refused() -> None:
    """`estat_ic.sthlp:76`: only one is allowed. Stata refuses rather than picking a precedence order."""

    with pytest.raises(ValueError, match="only one"):
        ws.estat_ic(_result(), aiccorrected=True, aicconsistent=True)
    with pytest.raises(ValueError, match="only one"):
        ws.estat_ic(_result(), all=True, aiccorrected=True)


def test_the_mode_is_recorded_on_the_result() -> None:
    """So a caller can tell which table a stored result would print."""

    assert ws.estat_ic(_result()).mode == "default"
    assert ws.estat_ic(_result(), aiccorrected=True).mode == "aiccorrected"
    assert ws.estat_ic(_result(), all=True).mode == "all"


def test_the_modes_really_differ_from_one_another() -> None:
    """A guard against a refactor collapsing them: each pair must produce different text."""

    texts = {
        "default": _text(),
        "aiccorrected": _text(aiccorrected=True),
        "aicconsistent": _text(aicconsistent=True),
        "all": _text(all=True),
    }
    assert len(set(texts.values())) == 4


def test_to_frame_is_unaffected_by_the_mode() -> None:
    """The tabular view carries every criterion either way; the switches choose a printed table, not a data set."""

    plain = ws.estat_ic(_result()).to_frame()
    corrected = ws.estat_ic(_result(), aiccorrected=True).to_frame()
    pd.testing.assert_frame_equal(plain, corrected)
