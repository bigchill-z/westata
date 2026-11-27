"""``vecrank ..., notrace``: suppress the whole table.

Audit 7.11 recorded notrace / ic / level99 / levela as missing.

MEASURED on StataNow 19.5:

    vecrank y1 y2, lags(1)              13 printed lines, 642 characters
    vecrank y1 y2, lags(1) notrace       1 printed line,   0 characters   <- nothing at all
    and `e(rank)` is EMPTY afterwards.

So notrace is not "hide the statistic column" -- Stata prints nothing and does not even estimate. That is why this is a
renderer-level flag returning the empty string rather than a row filter.

WHAT IS **NOT** IMPLEMENTED, and why no guess was made: ``ic`` appends a criteria block whose NUMBERS I reproduced
exactly (SBIC 6.340829 / HQIC 6.321126 / AIC 6.307730 on rank 0, and 5.933155 / 5.883898 / 5.850409 on rank 1), but
Stata's ``*`` lands on **rank 1 while the smallest SBIC is rank 2** (5.758438). ``e(rank)`` is empty after ``ic``, so the
selection rule is not exposed and is evidently not "the minimum". A ``*`` on the wrong rank is a wrong answer that reads
as a computed one, so the marker is omitted and the formula is recorded for a later round. ``levela`` only changes layout
and is likewise unimplemented.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 200):
    rng = np.random.default_rng(seed)
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y2[t - 1] + rng.normal()
    return np.column_stack([y1, y2])


def test_notrace_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert ws.vec_rank(_data(), lags=1, notrace=True) is not None


def test_notrace_prints_nothing() -> None:
    """MEASURED: 0 characters, not a shortened table."""

    assert str(ws.vec_rank(_data(), lags=1, notrace=True)) == ""


def test_the_default_still_prints_the_table() -> None:
    """The suppression must not leak into the ordinary path."""

    text = str(ws.vec_rank(_data(), lags=1))
    assert text
    assert "Johansen tests for cointegration" in text


def test_the_default_table_still_has_its_rows() -> None:
    text = str(ws.vec_rank(_data(), lags=1))
    assert "137.0691" in text
    assert "40.0621" in text


def test_the_estimate_is_still_available_under_notrace() -> None:
    """Unlike Stata -- which leaves e(rank) empty -- this returns a real result object, so the caller keeps the
    numbers while suppressing the table. That difference is deliberate and asserted here so it cannot drift
    silently."""

    result = ws.vec_rank(_data(), lags=1, notrace=True)
    assert int(result.rank) >= 0
    assert len(result.rows) >= 2


def test_the_critical_values_are_unaffected() -> None:
    plain = ws.vec_rank(_data(), lags=1)
    quiet = ws.vec_rank(_data(), lags=1, notrace=True)
    for left, right in zip(plain.rows, quiet.rows):
        if not (np.isfinite(left.trace_critical) and np.isfinite(right.trace_critical)):
            continue
        assert float(left.trace_critical) == pytest.approx(float(right.trace_critical))


def test_notrace_composes_with_level99() -> None:
    """Both flags together must still print nothing, and the 1% table must still be the one used."""

    result = ws.vec_rank(_data(), lags=1, notrace=True, level99=True)
    assert str(result) == ""
    # A TWO-variable system's 1% trace value is 20.04, not the 35.65 measured on the three-variable one -- the
    # table is indexed by rank, so the number depends on the system size.
    assert float(result.rows[0].trace_critical) == pytest.approx(20.04)


def test_notrace_composes_with_max() -> None:
    assert str(ws.vec_rank(_data(), lags=1, notrace=True, show_max=True)) == ""
