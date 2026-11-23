"""``corrgram ..., noplot``: drop the two character plots, and with them the scale row and 38 columns.

Section 9.5 records ``noplot`` as missing. It is implemented this round.

MEASURED on StataNow 19.5 (``corrgram y, lags(5)`` on a 120-row series)::

     LAG       AC       PAC      Q     Prob>Q  [Autocorrelation]  [Partial autocor]
    -------------------------------------------------------------------------------
    1        0.1359   0.1381   2.2731  0.1316          |-                 |-

    corrgram y, noplot lags(5)

     LAG       AC       PAC      Q     Prob>Q
    -----------------------------------------
    1        0.1359   0.1381   2.2731  0.1316

THREE THINGS CHANGE AND ALL THREE MUST: the ``-1  0  1`` scale row disappears (it labels the plots, so it has nothing
left to label), the two chart labels come off the header, and the rule narrows from 79 to 41 characters.

THE NUMBERS DO NOT MOVE. A `noplot` that re-computed anything, or that changed the width without dropping the canvas,
would either print different figures or raise on an out-of-range paint -- the latter is exactly what happened on the
first attempt here, because the row renderer paints into a canvas sized by the rule width.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `corrgram y, lags(5)`: (AC, PAC, Q, Prob>Q) per lag.
STATA_ROWS = [
    (0.1359, 0.1381, 2.2731, 0.1316),
    (0.1530, 0.1390, 5.1783, 0.0751),
    (0.2135, 0.1922, 10.884, 0.0124),
    (0.2274, 0.1832, 17.412, 0.0016),
    (0.0838, -0.0025, 18.306, 0.0026),
]


def _frame(seed: int = 4401, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    time = np.arange(1, n + 1)
    y = 1.0 + 0.3 * np.sin(time / 5.0) + rng.normal(size=n) * 0.5
    return pd.DataFrame({"y": y, "t": time})


def _corrgram(**kwargs):
    result = ws.Regress.from_formula("y ~ 1", _frame()).fit()
    return ws.estat_corrgram(result, time="t", lags=5, **kwargs)


def _rules(text: str) -> list[str]:
    return [line for line in text.split("\n") if line and set(line) == {"-"}]


def test_noplot_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert "LAG" in str(_corrgram(noplot=True))


def test_the_plots_disappear() -> None:
    text = str(_corrgram(noplot=True))
    assert "[Autocorrelation]" not in text
    assert "[Partial autocor]" not in text


def test_the_scale_row_disappears() -> None:
    """`-1  0  1` labels the plots; with no plots it has nothing to label."""

    text = str(_corrgram(noplot=True))
    assert "-1" not in text or " 0 " not in text
    assert " -1       0" not in text


def test_the_rule_narrows_to_41() -> None:
    plain = {len(rule) for rule in _rules(str(_corrgram()))}
    stripped = {len(rule) for rule in _rules(str(_corrgram(noplot=True)))}
    assert plain == {79}
    assert stripped == {41}


def test_the_statistics_are_unchanged_and_match_stata() -> None:
    """The numbers the test exists to report must be identical in both forms, and equal to Stata's."""

    for width_option in ({}, {"noplot": True}):
        rows = _corrgram(**width_option).rows
        for row, expected in zip(rows, STATA_ROWS):
            assert row.ac == pytest.approx(expected[0], abs=5e-5)
            assert row.pac == pytest.approx(expected[1], abs=5e-5)
            assert row.q == pytest.approx(expected[2], rel=1e-4)
            assert row.pvalue == pytest.approx(expected[3], abs=5e-5)


def test_the_printed_rows_carry_the_same_numbers() -> None:
    """Read from the rendered text, not the objects, so a formatting regression is caught too."""

    text = str(_corrgram(noplot=True))
    assert "0.1359" in text
    assert "0.1381" in text
    assert "2.2731" in text
    assert "0.1316" in text


def test_every_row_still_prints() -> None:
    rows = [line for line in str(_corrgram(noplot=True)).split("\n") if line[:1].isdigit()]
    assert len(rows) == 5


def test_the_default_still_plots() -> None:
    text = str(_corrgram())
    assert "[Autocorrelation]" in text
    assert "[Partial autocor]" in text
    assert max(len(rule) for rule in _rules(text)) == 79


def test_the_option_does_not_raise_on_the_canvas() -> None:
    """THE BUG THIS FILE GUARDS. Narrowing the rule while still painting into a canvas sized by it raised
    IndexError: list assignment index out of range. Rendering must be total, not merely correct when it survives."""

    assert str(_corrgram(noplot=True))


def test_to_frame_ignores_the_option() -> None:
    """The tabular view has no plots either way, so the flag must not change it."""

    plain = _corrgram().to_frame()
    stripped = _corrgram(noplot=True).to_frame()
    pd.testing.assert_frame_equal(plain, stripped)
