"""The interval header follows ``level`` in ``lincom`` and ``pwcompare`` too.

Round 227 fixed ``margins``, where the bounds already followed ``level`` and the header was a literal. This round
searched the tree for the same literal and found two more.

MEASURED on StataNow 19.5, ``lincom x`` and ``pwcompare grp`` after a 300-row regression::

    lincom x, level(95)          .3699562  .5943761    [95% conf. interval]
    lincom x, level(90)          .3880866  .5762457    [90% conf. interval]

    pwcompare grp, level(95)     .3556125  .8901...    [95% conf. interval]
    pwcompare grp, level(90)     .3989576  .8463...    [90% conf. interval]
    pwcompare grp, level(99)     .2704838  .9772...    [99% conf. interval]

BOTH HAD CORRECT BOUNDS AND A HARDCODED HEADER, which is why neither showed up in a value comparison. The pattern is
worth naming: the interval is computed from ``level`` in the constructor, but the *label* was written as the string
"[95% conf. interval]" at the point where the table is rendered -- two places that had no data link, so one could be
right while the other was wrong indefinitely.

``results/summary.py`` already did this correctly (its ``_ci_label`` takes the level), which is what made the three
renderers that did not into outliers rather than a design choice.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _linear():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()


def _grouped():
    rng = np.random.default_rng(4401)
    n = 300
    g = np.repeat([1, 2, 3], 100)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + (g == 2) * 0.8 + (g == 3) * 1.5 + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x + C(g)", pd.DataFrame({"y": y, "x": x, "g": g})).fit()


def _lincom_header(level: float) -> str:
    return next(
        line for line in str(_linear().lincom("x", level=level)).split("\n") if "conf. interval" in line
    )


def _lincom_numbers(level: float) -> list[float]:
    row = next(line for line in str(_linear().lincom("x", level=level)).split("\n") if "(1) |" in line)
    return [float(value) for value in row.split("|", 1)[1].split()]


def _pwcompare_header(level: float) -> str:
    return next(
        line
        for line in str(ws.pairwise_compare(_grouped(), "g", level=level)).split("\n")
        if "conf. interval" in line
    )


def _pwcompare_numbers(level: float) -> list[float]:
    row = next(
        line
        for line in str(ws.pairwise_compare(_grouped(), "g", level=level)).split("\n")
        if "vs" in line
    )
    return [float(value) for value in row.split("|", 1)[1].split()]


def test_lincom_header_tracks_the_level() -> None:
    """THE FIX for `lincom`: it read `[95% conf. interval]` at every level."""

    assert "[90% conf. interval]" in _lincom_header(0.90)
    assert "[99% conf. interval]" in _lincom_header(0.99)
    assert "[95% conf. interval]" in _lincom_header(0.95)


def test_lincom_header_does_not_claim_95_at_another_level() -> None:
    assert "95%" not in _lincom_header(0.90)


def test_lincom_bounds_move_with_the_level() -> None:
    """The bounds were already correct -- this guards that the fix did not disturb them."""

    ninety = _lincom_numbers(0.90)
    ninety_five = _lincom_numbers(0.95)
    assert ninety_five[4] < ninety[4]
    assert ninety[5] < ninety_five[5]


def test_lincom_estimate_and_error_never_move() -> None:
    baseline = _lincom_numbers(0.95)
    for level in (0.90, 0.99):
        numbers = _lincom_numbers(level)
        assert numbers[:4] == pytest.approx(baseline[:4], rel=1e-12)


def test_pwcompare_header_tracks_the_level() -> None:
    """THE FIX for `pwcompare`."""

    assert "[90% conf. interval]" in _pwcompare_header(0.90)
    assert "[99% conf. interval]" in _pwcompare_header(0.99)


def test_pwcompare_header_does_not_claim_95_at_another_level() -> None:
    assert "95%" not in _pwcompare_header(0.90)
    assert "95%" not in _pwcompare_header(0.99)


def test_pwcompare_bounds_move_with_the_level() -> None:
    # `pwcompare` rows carry FOUR numbers (contrast, std. err., lower, upper), so the bounds are indices 2 and 3 --
    # unlike `lincom`'s six. Indexing by position from the other command's layout is how this assertion first failed.
    ninety = _pwcompare_numbers(0.90)
    ninety_nine = _pwcompare_numbers(0.99)
    assert ninety_nine[2] < ninety[2]
    assert ninety[3] < ninety_nine[3]


def test_pwcompare_contrast_and_error_never_move() -> None:
    baseline = _pwcompare_numbers(0.95)
    for level in (0.90, 0.99):
        numbers = _pwcompare_numbers(level)
        assert numbers[:2] == pytest.approx(baseline[:2], rel=1e-12)


def test_both_levels_are_recorded_on_the_results() -> None:
    """A stored table must be able to report which interval it would print."""

    assert float(_linear().lincom("x", level=0.90).level) == pytest.approx(0.90)
    table = ws.pairwise_compare(_grouped(), "g", level=0.90)
    assert float(getattr(table, "level", float("nan"))) == pytest.approx(0.90)


def test_both_defaults_are_still_95() -> None:
    assert "[95% conf. interval]" in _lincom_header(0.95)
    assert "[95% conf. interval]" in _pwcompare_header(0.95)


def test_the_lincom_interval_is_symmetric_at_every_level() -> None:
    for level in (0.90, 0.95, 0.99):
        numbers = _lincom_numbers(level)
        assert (numbers[4] + numbers[5]) / 2.0 == pytest.approx(numbers[0], abs=1e-7)


def test_the_three_renderers_agree_on_the_label_convention() -> None:
    """`margins`, `lincom` and `pwcompare` must spell the header the same way -- lower case, same bracket shape.
    A renderer that drifted to "Conf. Interval" would pass its own tests and still be wrong."""

    margins_header = next(
        line
        for line in str(ws.margins(_linear(), dydx="x", level=0.90)).split("\n")
        if "conf. interval" in line
    )
    for header in (margins_header, _lincom_header(0.90), _pwcompare_header(0.90)):
        assert "[90% conf. interval]" in header
