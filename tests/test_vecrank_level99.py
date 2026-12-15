"""``vecrank ..., level99``: switch the critical-value column from 5% to 1%.

Audit 7.11 recorded notrace / ic / level99 / levela as missing.

MEASURED on StataNow 19.5, and the measurement determines how much code each option needs:

    vecrank y1 y2 y3, lags(1)               13 printed lines, 642 characters
    vecrank ..., level99                   13 printed lines, 642 characters  <- SAME SIZE
    vecrank ..., levela                    12 printed lines, 715 characters
    vecrank ..., ic                        20 printed lines, 1089 characters
    vecrank ..., notrace                    1 printed line, 0 characters     <- NOTHING PRINTED

`level99` LOOKS LIKE IT DOES NOTHING BY THE LINE COUNT, and that is the trap: the statistic column is identical and only
the threshold moves. On a 3-variable system:

    rank   trace statistic    5% value    1% value
       0          337.4218       29.68       35.65
       1          166.1602       15.41       20.04
       2           74.3245        3.76        6.65

So implementing it means a second table, not a flag on one number. The 1% values below were read from live runs across
all five trend specifications and are stored ascending to match the existing 5% tables (Stata prints them in descending
rank order).
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 300):
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    y3 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y2[t - 1] + 0.1 * y3[t - 1] + rng.normal()
        y3[t] = 0.4 * y3[t - 1] + rng.normal()
    return np.column_stack([y1, y2, y3])


def _critical(**kwargs):
    result = ws.vec_rank(_data(), lags=1, **kwargs)
    return [getattr(row, "trace_critical", None) for row in result.rows]


def test_level99_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert ws.vec_rank(_data(), lags=1, level99=True) is not None


def test_the_five_percent_values_are_unchanged() -> None:
    """MEASURED: 29.68 / 15.41 / 3.76 for ranks 0..2."""

    critical = _critical()
    assert float(critical[0]) == pytest.approx(29.68)
    assert float(critical[1]) == pytest.approx(15.41)
    assert float(critical[2]) == pytest.approx(3.76)


def test_the_one_percent_values_match_stata() -> None:
    """MEASURED: 35.65 / 20.04 / 6.65 for ranks 0..2."""

    critical = _critical(level99=True)
    assert float(critical[0]) == pytest.approx(35.65)
    assert float(critical[1]) == pytest.approx(20.04)
    assert float(critical[2]) == pytest.approx(6.65)


def test_the_one_percent_threshold_is_stricter_than_five() -> None:
    """A 1% rejection region must be smaller, so every threshold has to be LARGER. A copy-paste that left one table
    unchanged would break this."""

    for loose, strict in zip(_critical(), _critical(level99=True)):
        if not (np.isfinite(loose) and np.isfinite(strict)):
            continue
        assert float(strict) > float(loose)


def test_the_statistic_itself_does_not_change() -> None:
    """MEASURED: only the critical column moves -- the trace statistics are identical between the two runs."""

    plain = ws.vec_rank(_data(), lags=1)
    strict = ws.vec_rank(_data(), lags=1, level99=True)
    for left, right in zip(plain.rows, strict.rows):
        if left.trace is None or right.trace is None:
            continue
        if not (np.isfinite(float(left.trace)) and np.isfinite(float(right.trace))):
            continue
            continue
        assert float(left.trace) == pytest.approx(float(right.trace))


@pytest.mark.parametrize("trend,expected", [
    ("none", [22.99, 15.69, 6.51]),
    ("rconstant", [26.81, 20.20, 12.97]),
    ("constant", [25.52, 18.63, 6.65]),
    ("rtrend", [30.34, 23.65, 16.26]),
    ("trend", [28.83, 21.47, 6.40]),
])
def test_level99_applies_to_both_tables_and_frame(trend, expected):
    loose = ws.vec_rank(_data(), lags=1, trend=trend, show_max=True)
    strict = ws.vec_rank(_data(), lags=1, trend=trend, show_max=True, level99=True)
    assert str(strict).count("1%") == 2
    assert "5%" not in str(strict)
    frame = strict.to_frame()
    assert "max_5pct" not in frame and "trace_5pct" not in frame
    np.testing.assert_array_equal(frame["max_1pct"].iloc[:-1], expected)
    for key in ("trace", "max"):
        assert (frame[key + "_1pct"].iloc[:-1] > loose.to_frame()[key + "_5pct"].iloc[:-1]).all()


def test_a_trend_specification_uses_its_own_one_percent_values() -> None:
    """`trend("none")` must not borrow the constant case's numbers: 1% is 29.75 there against 35.65."""

    result = ws.vec_rank(_data(), lags=1, trend="none", level99=True)
    first = float(getattr(result.rows[0], "trace_critical", float("nan")))
    assert first == pytest.approx(29.75, abs=5e-3)
    assert first != pytest.approx(35.65, abs=1e-3)


def test_the_default_is_five_percent() -> None:
    assert float(_critical()[0]) == pytest.approx(29.68)
