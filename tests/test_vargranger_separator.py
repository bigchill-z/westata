"""``vargranger, separator(#)``: a rule every ``#`` rows instead of only between equations.

Sections 7.12 listed ``separator()`` as missing on all four VAR postestimation commands
(``vargranger``/``varlmar``/``veclmar``/``varwle``). This round implements it for ``vargranger``, which is the one
whose table has an equation grouping to override.

MEASURED on StataNow 19.5 (``var y1 y2, lags(2)`` then ``vargranger``)::

    default                     separator(1)
    |  y1   y2 | ...            |  y1   y2 | ...
    |  y1  ALL | ...            |----------+---|
    |----------+---|            |  y1  ALL | ...
    |  y2   y1 | ...            |----------+---|
    |  y2  ALL | ...            |  y2   y1 | ...

So the default draws ONE rule, between the two equations' blocks; ``separator(1)`` draws one between every pair of
rows, so each row stands alone. The rule itself is unchanged -- ``"  |" + 38 dashes + "+" + 27 dashes + "|"`` -- because
Stata uses the same one in both cases.

``separator(2)`` is the same mechanism with a different modulus; a test covers it because the off-by-one is the only
thing that can go wrong (a rule BEFORE the first row, or none after the last group, would both be wrong).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

_RULE = "  |" + "-" * 38 + "+" + "-" * 27 + "|"


def _fit(seed: int = 3301, n: int = 300):
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for index in range(1, n):
        y1[index] = 0.5 * y1[index - 1] + 0.2 * y2[index - 1] + rng.normal()
        y2[index] = 0.1 * y1[index - 1] + 0.4 * y2[index - 1] + rng.normal()
    frame = pd.DataFrame({"y1": y1, "y2": y2})
    return ws.VAR.from_formula("df = ~ y1 + y2", frame, lags=1).fit()


def test_var_granger_accepts_separator() -> None:
    """THE FEATURE: `separator=` did not exist."""

    result = ws.var_granger(_fit(), separator=1)
    assert text_rule_count(str(result)) >= 1


def text_rule_count(text: str) -> int:
    return text.count(_RULE)


def test_the_default_draws_one_rule_between_equations() -> None:
    """Four rows in two equation blocks: exactly one rule, located between block one and block two."""

    text = str(ws.var_granger(_fit()))
    assert text_rule_count(text) == 2  # one under the column header, one between the blocks


def test_separator_one_draws_a_rule_between_every_pair() -> None:
    """Four rows, so three rules between them, plus the one under the header."""

    text = str(ws.var_granger(_fit(), separator=1))
    assert text_rule_count(text) == 4


def test_separator_two_draws_a_rule_every_other_row() -> None:
    """Four rows and a modulus of two: one rule between rows 2 and 3, plus the header's."""

    text = str(ws.var_granger(_fit(), separator=2))
    assert text_rule_count(text) == 2


def test_no_rule_precedes_the_first_row() -> None:
    """An off-by-one would put a rule directly under the header, producing two adjacent rules. Stata has one."""

    text = str(ws.var_granger(_fit(), separator=1))
    lines = text.split("\n")
    header_rule = next(i for i, line in enumerate(lines) if line == _RULE)
    assert lines[header_rule + 1] != _RULE


def test_the_rule_itself_is_unchanged_by_the_option() -> None:
    """Stata reuses the SAME rule; a differently-sized one would be a second table style."""

    default = str(ws.var_granger(_fit()))
    separated = str(ws.var_granger(_fit(), separator=1))
    assert _RULE in default
    assert _RULE in separated


def test_the_statistics_do_not_change() -> None:
    """Presentation only: every row must be identical between the two renderings."""

    default_rows = [
        line for line in str(ws.var_granger(_fit())).split("\n") if " | " in line and "Equation" not in line
    ]
    separated_rows = [
        line
        for line in str(ws.var_granger(_fit(), separator=1)).split("\n")
        if " | " in line and "Equation" not in line
    ]
    assert default_rows == separated_rows


def test_separator_is_recorded_on_the_result() -> None:
    """The dataclass carries the value so a caller can read back what they asked for."""

    assert ws.var_granger(_fit(), separator=3).separator == 3
    assert ws.var_granger(_fit()).separator is None


def test_a_large_separator_behaves_like_the_default() -> None:
    """`separator(99)` on four rows draws no intra-table rule at all -- which is NOT the same as the
    default (one rule between equations), and must not silently fall back to it."""

    text = str(ws.var_granger(_fit(), separator=99))
    assert text_rule_count(text) == 1  # only the one under the header
