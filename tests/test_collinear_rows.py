"""Collinear regressors print as ``(omitted)``, not as a row of zeros.

Audit lists ``collinear`` as an open option in nine sections. MEASURED on StataNow 19.5, ``regress y x1 x2 x3``
with ``x3 = x1 + x2``:

    reg y x1 x2 x3, collinear     ->  option collinear not allowed      r(198)
    reg y x1 x2 x3                ->  note: x2 omitted because of collinearity.
                                          x2 |          0  (omitted)

So ``collinear`` IS NOT AN OPTION STATA ACCEPTS on ``regress``: keeping the dropped regressor in the table is the
DEFAULT. Nine audit rows listing it as an option to implement were describing behaviour that is already
unconditional.

WHAT WAS ACTUALLY WRONG HERE was the ROW: a dropped regressor printed as

    x3 |          0          0        .       .            0           0

A zero coefficient with a zero standard error and missing statistics reads as AN ESTIMATE OF EXACTLY ZERO -- the
opposite of what happened, which is that the coefficient could not be identified at all.

OURS NOW PRINTS ``x3 |          0  (omitted)``, matching Stata character for character.

ONE DIFFERENCE REMAINS AND IS NOT HIDDEN: with ``x3 = x1 + x2`` any of the three could be dropped, and Stata drops
``x2`` while this package drops ``x3``. The choice depends on the column order the backend's decomposition visits;
both are equally valid regressions, but a character-for-character comparison against Stata will differ in WHICH
variable carries the note.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _collinear_fit():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    x3 = x1 + x2
    y = 1.0 + 0.5 * x1 + rng.normal(size=n)
    return (
        ws.Regress.from_formula(
            "y ~ x1 + x2 + x3", pd.DataFrame({"y": y, "x1": x1, "x2": x2, "x3": x3})
        ).fit()
    )


def _rows(text: str) -> list[str]:
    return [line for line in text.split("\n") if "|" in line and not line.startswith("-")]


def test_a_dropped_regressor_prints_omitted() -> None:
    """THE FIX. Before it the row was `0  0  .  .  0  0`, which claims the coefficient IS zero."""

    rows = _rows(_collinear_fit().summary())
    assert any("(omitted)" in row for row in rows)


def test_the_omitted_row_matches_stats_layout() -> None:
    """`x2 |          0  (omitted)` -- the `0` right-aligned in the coefficient field, two spaces, then the
    marker where the standard error would start."""

    omitted = next(row for row in _rows(_collinear_fit().summary()) if "(omitted)" in row)
    name_field, _, values = omitted.partition("|")
    assert values == "          0  (omitted)"
    assert name_field.endswith(" ")


def test_the_note_above_the_table_is_present() -> None:
    """Stata prints `note: x2 omitted because of collinearity.` above the rule; the row alone would not say
    WHY."""

    assert "omitted because of collinearity" in _collinear_fit().summary()


def test_the_identified_coefficients_still_print() -> None:
    """The fix must not swallow the surviving rows: x1's coefficient is .4964179 on this fixture."""

    rows = _rows(_collinear_fit().summary())
    assert any("x1" in row and ".4964179" in row for row in rows)


def test_a_legitimately_zero_coefficient_is_not_marked_omitted() -> None:
    """THE GUARD AGAINST OVER-REACH. The test is the WHOLE ROW being degenerate, not the coefficient being zero:
    a real estimate that happens to be 0 to the printed precision must keep its standard error."""

    rng = np.random.default_rng(11)
    n = 400
    x = rng.normal(size=n)
    # Construct y with exactly zero slope: orthogonalise the noise against x.
    noise = rng.normal(size=n)
    noise = noise - (noise @ x / (x @ x)) * x
    y = 5.0 + noise
    fitted = ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()
    rows = _rows(fitted.summary())
    slope_row = next(row for row in rows if row.strip().startswith("x |"))
    assert "(omitted)" not in slope_row


def test_the_panel_absorbed_path_is_unaffected() -> None:
    """`omitted_columns` (panel/areg absorption) has its own rendering; the new post-process must not double-mark
    those rows."""

    rng = np.random.default_rng(3)
    rows = []
    for unit in range(20):
        effect = rng.normal()
        for period in range(1, 6):
            x = rng.normal()
            rows.append((unit + 1, period, x, 1.0 + 0.5 * x + effect + rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "x", "y"])
    fitted = ws.PanelRegressFE.from_formula("y ~ x", frame, entity="id", time="t").fit()
    assert fitted.summary().count("(omitted)") <= 2


def test_the_summary_is_unchanged_when_nothing_is_collinear() -> None:
    """Every ordinary fit must render exactly as before; the post-process only fires on degenerate rows."""

    rng = np.random.default_rng(5)
    n = 150
    x = rng.normal(size=n)
    y = 1.0 + 2.0 * x + rng.normal(size=n)
    text = ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit().summary()
    assert "(omitted)" not in text
    assert "Std. err." in text
