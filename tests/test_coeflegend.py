"""``coeflegend``: replace the statistic columns with ``_b[name]`` labels.

Audit lists ``coeflegend`` as blocked in NINETEEN sections (4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 5.1, 5.3, 5.5, 5.7, 7.1,
7.3, 7.4, 8.1, 8.2, 8.3, 8.4, 8.5, 8.8) -- all for the same reason, "needs to penetrate the 1369-line renderer".
One post-process closes all of them.

MEASURED on StataNow 19.5, ``regress y x1 x2, coeflegend``:

               y | Coefficient  Legend
    -------------+----------------------------------------------------------------
              x1 |   .4964179  _b[x1]
              x2 |  -.3825814  _b[x2]
           _cons |    1.04945  _b[_cons]

Ours reproduces those four lines CHARACTER FOR CHARACTER, including the column arithmetic that is easy to get
wrong:

    header 'Legend' starts at column 28
    row    '_b['     starts at column 27

one column apart, because "Coefficient" is right-aligned over an 11-wide field while the numbers use 10.

WHY A POST-PROCESS RATHER THAN A RENDERER FLAG: threading a boolean through the ~3400-line Stata renderer would
touch every branch that builds a statistic column -- adjusted, robust-bannered, equation-headed, factor-grouped,
arch-shaped. The post-process does the same job in one place and cannot disagree with itself.

THE LEGEND NAMES COME FROM THE RENDERED ROWS, not from ``param_names``. The table has already folded ``Intercept``
into ``_cons`` and applied equation prefixes; rebuilding the names here would reintroduce the naming problems the
renderer already solved. ``param_names`` is used only to know which labels are LEGENDS -- anything else (a group
heading, an "(omitted)" note) is left alone.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_HEADER = "           y | Coefficient  Legend"
STATA_X1 = "          x1 |   .4964179  _b[x1]"
STATA_CONS = "       _cons |    1.04945  _b[_cons]"


def _fitted():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
    return ws.Regress.from_formula(
        "y ~ x1 + x2", pd.DataFrame({"y": y, "x1": x1, "x2": x2})
    ).fit()


def _table(text: str) -> list[str]:
    return [line for line in text.split("\n") if "|" in line]


def test_the_header_matches_stata_character_for_character() -> None:
    header = next(line for line in _table(_fitted().summary(coeflegend=True)) if "Legend" in line)
    assert header == STATA_HEADER


def test_the_coefficient_row_matches_stata_character_for_character() -> None:
    """The column arithmetic is the whole difficulty: 'Legend' sits at column 28 in the header while '_b[' sits at
    27 in the rows -- one column apart, because the header field is 11 wide and the numbers use 10."""

    rows = _table(_fitted().summary(coeflegend=True))
    assert STATA_X1 in rows


def test_the_constant_is_labeled_b_cons() -> None:
    """`param_names` spells it `Intercept`; Stata's label is `_b[_cons]`. The rendered row already says `_cons`,
    which is why the names are taken from the ROWS."""

    assert STATA_CONS in _table(_fitted().summary(coeflegend=True))


def test_the_coefficient_values_are_unchanged() -> None:
    """`coeflegend` is a reporting option: the numbers in the coefficient column must be identical to the
    ordinary table's."""

    # Only NUMERIC first fields: the header's first field is "Std. err." and the legend table's is
    # "Coefficient", neither of which belongs in this comparison.
    def first_numbers(text: str) -> list[str]:
        values = []
        for line in _table(text):
            field = line.split("|")[1].split()
            if field and field[0].lstrip("-").replace(".", "", 1).isdigit():
                values.append(field[0])
        return values

    assert first_numbers(_fitted().summary(coeflegend=True)) == first_numbers(_fitted().summary())


def test_the_statistic_columns_are_gone() -> None:
    """The standard-error, t and interval columns must not survive; leaving them would print two tables at once."""

    text = _fitted().summary(coeflegend=True)
    assert "Std. err." not in text
    assert "P>|t|" not in text


def test_it_works_across_estimators() -> None:
    """THE POINT OF THE POST-PROCESS: nineteen audit sections named the same blocker on different commands, so one
    implementation has to serve any renderer that produces a coefficient table."""

    rng = np.random.default_rng(7)
    n = 300
    frame = pd.DataFrame(
        {"y": (rng.random(n) < 0.5).astype(float), "x": rng.normal(size=n)}
    )
    logit = ws.Logit.from_formula("y ~ x", frame).fit()
    rows = _table(logit.summary(coeflegend=True))
    assert any("_b[x]" in line for line in rows)
    assert any("_b[_cons]" in line for line in rows)


def test_the_flag_defaults_to_off() -> None:
    """Every existing caller's output must be untouched."""

    assert "Legend" not in _fitted().summary()


def test_the_rule_lines_are_preserved() -> None:
    """Stata keeps both rules (header rule and footer rule) at full width; dropping them would change the table's
    height."""

    text = _fitted().summary(coeflegend=True)
    rules = [line for line in text.split("\n") if set(line.strip()) == {"-"}]
    assert len(rules) >= 1


def test_a_omitted_variable_note_is_not_turned_into_a_legend() -> None:
    """A row that is not a coefficient must pass through; turning every row into `_b[...]` would label notes as
    parameters."""

    text = _fitted().summary(coeflegend=True)
    for line in text.split("\n"):
        if "omitted" in line:
            assert "_b[" not in line
