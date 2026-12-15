"""Stata notrace suppresses only the trace table."""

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
    text = str(ws.vec_rank(_data(), lags=1, notrace=True, show_max=True))
    assert "Trace" not in text
    assert "------Eigenvalue-----" in text
    assert "* selected rank" not in text
