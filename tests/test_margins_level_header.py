"""``margins ..., level(#)``: the header was hardcoded to 95% while the bounds already followed the level.

Section 9.1 recorded ``level(#)`` as implemented. Checking it found the numbers right and the LABEL wrong, which is
the worse of the two: a table that says "[95% conf. interval]" over a 90% interval is not merely mislabelled, it states
something false about the numbers underneath.

MEASURED on StataNow 19.5 (``margins, dydx(x)`` after a 300-row regression)::

    level(95)   x | .4821662 .0570185 8.46 0.000   .3699562  .5943761   header [95% conf. interval]
    level(90)   x | .4821662 .0570185 8.46 0.000   .3880866  .5762457   header [90% conf. interval]
    level(99)   x | .4821662 .0570185 8.46 0.000   .3343498  .6299825   header [99% conf. interval]

THE BOUNDS WERE ALREADY CORRECT. Only ``_header`` hardcoded the "95%", so before the fix all three forms printed the
same header over three different intervals. The estimate, standard error and statistic never move.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5: level -> (lower, upper).
STATA_BOUNDS = {
    0.95: (0.3699562, 0.5943761),
    0.90: (0.3880866, 0.5762457),
    0.99: (0.3343498, 0.6299825),
}


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()


def _text(level: float) -> str:
    return str(ws.margins(_result(), dydx="x", level=level))


def _header(level: float) -> str:
    return next(line for line in _text(level).split("\n") if "conf. interval" in line)


def _numbers(level: float) -> list[float]:
    row = next(line for line in _text(level).split("\n") if line.strip().startswith("x |"))
    return [float(value) for value in row.split("|", 1)[1].split()]


def test_the_header_tracks_the_level() -> None:
    """THE FIX. It read `[95% conf. interval]` at every level."""

    assert "[90% conf. interval]" in _header(0.90)
    assert "[99% conf. interval]" in _header(0.99)
    assert "[95% conf. interval]" in _header(0.95)


def test_the_header_does_not_claim_95_at_another_level() -> None:
    """The specific failure: a 90% interval under a 95% label."""

    assert "95%" not in _header(0.90)
    assert "95%" not in _header(0.99)


def test_the_bounds_match_stata() -> None:
    for level, (lower, upper) in STATA_BOUNDS.items():
        numbers = _numbers(level)
        assert numbers[4] == pytest.approx(lower, abs=5e-7), level
        assert numbers[5] == pytest.approx(upper, abs=5e-7), level


def test_the_estimate_and_error_never_move() -> None:
    """The level changes the critical value, not the quantity being estimated."""

    baseline = _numbers(0.95)
    for level in STATA_BOUNDS:
        numbers = _numbers(level)
        assert numbers[:4] == pytest.approx(baseline[:4], rel=1e-12)


def test_a_higher_level_widens_the_interval() -> None:
    ninety = _numbers(0.90)
    ninety_five = _numbers(0.95)
    ninety_nine = _numbers(0.99)
    assert ninety_nine[4] < ninety_five[4] < ninety[4]
    assert ninety[5] < ninety_five[5] < ninety_nine[5]


def test_the_interval_is_symmetric_about_the_estimate() -> None:
    for level in STATA_BOUNDS:
        numbers = _numbers(level)
        assert (numbers[4] + numbers[5]) / 2.0 == pytest.approx(numbers[0], abs=1e-7)


def test_the_level_is_recorded_on_the_result() -> None:
    """So a caller can tell which interval a stored table would print."""

    reported = ws.margins(_result(), dydx="x", level=0.90)
    assert float(getattr(reported, "level", float("nan"))) == pytest.approx(0.90)


def test_the_default_is_still_95() -> None:
    text = str(ws.margins(_result(), dydx="x"))
    assert "[95% conf. interval]" in text


def test_the_half_width_over_the_error_is_the_critical_value() -> None:
    """Arithmetic rather than transcription: (upper - lower)/2 / se must equal t(0.975, df)."""

    from scipy import stats as _stats

    reported = ws.margins(_result(), dydx="x", level=0.90)
    numbers = _numbers(0.90)
    half_width = (numbers[5] - numbers[4]) / 2.0
    expected = float(_stats.t.ppf(0.95, float(_result().df_resid)))
    assert half_width / numbers[1] == pytest.approx(expected, rel=1e-6)
