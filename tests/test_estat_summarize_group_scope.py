"""``estat summarize`` has no ``group`` option, and the audit now says so correctly.

Section 9.5 listed ``group`` as ``❌`` -- "not implemented" -- which implies work remaining on our side. That is wrong,
and the distinction matters because it inflates the apparent backlog: a reader working down the ``❌`` rows would try
to build an option that Stata itself refuses.

MEASURED on StataNow 19.5::

    estat summarize, group     ->  option group incorrectly specified
                                   r(198)

``estat_summarize.sthlp`` says why:

    32    {opt gro:up} display summary by group; only after {cmd:sem} and {cmd:gsem}
    84-85 {opt group} is only allowed after {cmd:sem} or {cmd:gsem} with a {opt group()} variable

So ``group`` is not a display switch of ``estat summarize`` at all -- it belongs to the ``sem``/``gsem`` path. This
package has no ``sem`` or ``gsem``, so there is nothing for the option to group. The row is now ``⛔`` (excluded,
because the prerequisite command does not exist) rather than ``❌``.

A TEST PINS THE REASONING, not just the label: if ``sem``/``gsem`` is ever added, the first assertion below fails and
whoever adds it will find this note, which is the right moment to revisit the option.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws


def test_westata_has_no_sem_or_gsem() -> None:
    """THE PREREQUISITE. `group` only exists after these commands, so without them it has no meaning here."""

    names = {name.lower() for name in dir(ws)}
    assert "sem" not in names
    assert "gsem" not in names


def test_estat_summarize_does_not_take_group() -> None:
    """And it will not, while the prerequisite is missing."""

    parameters = set(inspect.signature(ws.estat_summarize).parameters)
    assert "group" not in parameters


def test_the_options_it_does_support_still_work() -> None:
    """The gap is confined to `group`; the rest of the command is unaffected."""

    rng = np.random.default_rng(4401)
    n = 200
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    result = ws.Regress.from_formula("y ~ x", frame).fit()

    base = str(ws.estat_summarize(result, data=frame))
    assert "Estimation sample" in base

    # `noheader` drops the title line, and `labels` / `equation` are accepted without error.
    assert "Estimation sample" not in str(ws.estat_summarize(result, data=frame, noheader=True))
    # `labels` takes a MAPPING of variable name to label, not a flag -- passing True raises
    # "labels must be a mapping of variable name to label; got bool".
    assert str(ws.estat_summarize(result, data=frame, labels={"x": "Regressor"}))
    assert str(ws.estat_summarize(result, data=frame, equation=True))


def test_the_reasoning_is_recorded_in_the_audit() -> None:
    """The audit row itself must name the prerequisite, so the next reader does not re-open this as a TODO."""

    text = open(r"docs/OPTION_COVERAGE_AUDIT.md", encoding="utf-8").read()
    row = next(
        line for line in text.split("\n") if line.startswith("| `estat summarize`")
    )
    assert "sem" in row
    assert "13.249" in row
