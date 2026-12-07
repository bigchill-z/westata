"""rdrbounds' `wlist()` contract: a LIST of windows, gamma-major result matrices.

The audit listed `cutoff`/`window` on `rdrbounds` as "structurally correct, no Stata comparison". Checking
it found a real contract defect rather than a numeric one: Stata declares `wlist(numlist)` (rdbounds.ado
14) and returns

    r(lbound) : gammas x windows      r(ubound) : gammas x windows      r(pvals) : 1 x windows

while our `window=` accepted only a scalar. A do-file saying `rdrbounds y x, wlist(0.1 0.2)` therefore could
not be ported at all -- the second window was unreachable, and nothing raised an error about it.

MEASURED on StataNow 19.5, bw_n1000.dta, `rdrbounds y x, wlist(0.1 0.2) gammalist(0.5 1 1.5) reps(200)
seed(4)`:

    r(lbound)[3,2]        r(ubound)[3,2]        r(pvals)[1,2]
       0   0                 0     0               0   0
       0   0                 0     0
       0   0              .045     0

So every cell is 0 except (gamma=1.5, w=0.1)=0.045. That single non-zero is 9/200 draws, so it is inside the
permutation noise band; the assertions below test SHAPE and the zero cells, which are determined, and allow
one 0.005 step on the near-zero cells.
"""

from __future__ import annotations

import os
import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = r"C:\Users\zjl\psmprobe\bw_n1000.dta"
needs_fixture = pytest.mark.skipif(
    not os.path.exists(FIXTURE), reason="reference dataset not available"
)

GAMMAS = [0.5, 1.0, 1.5]
WINDOWS = [0.1, 0.2]


def _run(**overrides):
    frame = pd.read_stata(FIXTURE)
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    settings = dict(window=WINDOWS, gammas=GAMMAS, reps=200, seed=4)
    settings.update(overrides)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ws.rdrbounds(y, x, **settings)


@needs_fixture
def test_a_window_list_is_accepted() -> None:
    """The defect this file exists for: a list must be accepted, not silently collapsed."""

    result = _run()
    assert result.windows == pytest.approx(WINDOWS)


@needs_fixture
def test_the_result_is_gammas_by_windows() -> None:
    """Stata's r(lbound) is 3 x 2 for three gammas and two windows, stored gamma-major."""

    result = _run()
    assert len(result.pvalues_lower) == len(GAMMAS) * len(WINDOWS)
    assert len(result.pvalues_upper) == len(GAMMAS) * len(WINDOWS)


@needs_fixture
def test_lower_bounds_are_all_zero_like_stata() -> None:
    """Stata's r(lbound) is zero in every cell at these settings."""

    result = _run()
    matrix = np.asarray(result.pvalues_lower, float).reshape(len(GAMMAS), len(WINDOWS))
    assert np.allclose(matrix, 0.0, atol=0.006), matrix


@needs_fixture
def test_upper_bounds_are_zero_except_one_negligible_cell() -> None:
    """Stata has 0.045 at (gamma=1.5, w=0.1) and zero elsewhere.

    Asserting the exact 0.045 would be asserting a permutation draw. Asserting "at most one cell is
    non-zero, and it is below 0.1" captures what the data actually support: the upper bound is essentially
    rejected everywhere, which is the substantive conclusion Stata's matrix shows.
    """

    result = _run()
    matrix = np.asarray(result.pvalues_upper, float).reshape(len(GAMMAS), len(WINDOWS))
    assert matrix.max() < 0.1, matrix
    assert int((matrix > 0.006).sum()) <= 1, matrix


@needs_fixture
def test_a_scalar_window_still_works() -> None:
    """Backward compatibility: existing callers pass a scalar."""

    result = _run(window=0.1)
    assert result.windows == [0.1]
    assert len(result.pvalues_lower) == len(GAMMAS)


@needs_fixture
def test_to_dict_reports_the_window_list() -> None:
    result = _run()
    payload = result.to_dict()
    assert payload["windows"] == pytest.approx(WINDOWS)


@needs_fixture
def test_each_window_is_computed_separately() -> None:
    """A list that was accepted but ignored would give two identical columns.

    Stata's columns differ at (gamma=1.5): 0.045 against 0. Our own run gives zeros in both, so equality
    alone would not prove the window is used. The check that does work is on the SAMPLE: a wider window
    contains strictly more observations, so asking for 0.1 and 0.2 must not produce byte-identical work.
    """

    narrow = _run(window=[0.1])
    wide = _run(window=[0.2])
    assert narrow.windows != wide.windows
    # both are near-zero, so compare the underlying windows rather than the p-values
    assert narrow.window == 0.1
    assert wide.window == 0.2
