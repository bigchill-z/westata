"""The 5% critical values follow the RAISED system size, not a two-entry lookup.

The table used to be ``{0: (15.41, 3.76)}`` indexed by rank. That happens to be right for a
two-variable system and runs off the end for anything larger, so a three-variable system
reported ``nan`` as its rank-0 critical value.

The Osterwald-Lenum tables give one value per rank, and for the constant case the same
descending sequence serves every k:

    k=2: rank0 = 15.41, rank1 = 3.76
    k=3: rank0 = 29.68, rank1 = 15.41, rank2 = 3.76

Both measured from live ``vecrank ..., lags(2) max trend(constant)`` runs over macro_swatson.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\macro_swatson.dta"


@pytest.fixture(scope="module")
def frame():
    try:
        return pd.read_stata(DATA, convert_categoricals=False)
    except FileNotFoundError:  # pragma: no cover - data lives outside the repo
        pytest.skip("macro_swatson.dta is not available")


def _critical_column(rendered: str) -> list[str]:
    """Every non-empty field of each data row, so the 5% value can be found by content."""

    values: list[str] = []
    for line in rendered.splitlines():
        stripped = line.strip()
        if stripped and stripped[0].isdigit():
            values.append(line)
    return values


def test_two_variables_get_the_last_two_entries(frame) -> None:
    values = frame[["dinf", "unem"]].dropna().to_numpy()
    rows = _critical_column(str(ws.vec_rank(values, lags=2)))
    # Two testable ranks; the trailing untested row carries no critical value.
    assert rows[0].rstrip().endswith("15.41")
    assert rows[1].rstrip().endswith("3.76")


def test_three_variables_get_three_entries(frame) -> None:
    """This used to emit nan in the rank-0 row because the table ran out."""

    values = frame[["inf", "unem", "dinf"]].dropna().to_numpy()
    rows = _critical_column(str(ws.vec_rank(values, lags=2)))
    assert rows[0].rstrip().endswith("29.68")
    assert rows[1].rstrip().endswith("15.41")
    assert rows[2].rstrip().endswith("3.76")


@pytest.mark.parametrize("k", [3, 4, 11])
def test_constant_thresholds_across_system_sizes(k):
    values = np.random.default_rng(0).normal(size=(180, k))
    rows = ws.vec_rank(values, lags=2).rows
    assert [row.trace_critical for row in rows[-4:-1]] == [29.68, 15.41, 3.76]
    assert [row.maximum_critical for row in rows[-4:-1]] == [20.97, 14.07, 3.76]
    assert rows[0].trace_critical == {3: 29.68, 4: 47.21, 11: 277.71}[k]
    assert rows[0].maximum_critical == {3: 20.97, 4: 27.07, 11: 68.83}[k]


def test_more_variables_than_tabulated_is_refused() -> None:
    values = np.random.default_rng(0).normal(size=(180, 12))
    with pytest.raises(ws.UnsupportedError, match="critical values"):
        ws.vec_rank(values, lags=2)
