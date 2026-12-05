"""Lock the `if`-conditional rerun: `teffects psmatch (...) if outside==0, atet nn(4)`.

StataNow 19.5 on nsw_dw:
    step 1  atet nn(4) caliper(0.0135) osample(outside)   -> r(459), outside has 34 ones
    step 2  atet nn(4) if outside==0                      -> atet 1697.0699928748,
                                                             se 767.9970785940, N 411
    `if` is exactly "drop those rows and re-estimate": dropping them by hand gives the identical
    numbers, so the propensity model is REFIT on the 411-row subsample.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)

STATA_ATET = 1697.0699928748
STATA_SE = 767.9970785940
STATA_N = 411


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


def _outside_marker(y, d, x):
    try:
        ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
    except Exception as exc:  # noqa: BLE001
        return np.asarray(exc.out_of_sample)
    raise AssertionError("the caliper run should have refused with r(459)")


@needs_nsw
def test_if_conditional_rerun_matches_stata(nsw) -> None:
    y, d, x = nsw
    outside = _outside_marker(y, d, x)
    assert int(outside.sum()) == 34

    keep = ~outside
    result = ws.teffects_psmatch(
        y[keep], d[keep], x[keep], estimand="atet", nneighbor=4
    )
    assert int(keep.sum()) == STATA_N
    assert float(result.atet) == pytest.approx(STATA_ATET, rel=1e-10)
    assert float(result.se) == pytest.approx(STATA_SE, rel=1e-10)


@needs_nsw
def test_the_if_condition_is_a_row_subset_not_a_weight(nsw) -> None:
    """`if` must drop rows, so the refit sees 411 observations -- not 445 with zero weights."""
    y, d, x = nsw
    outside = _outside_marker(y, d, x)
    keep = ~outside
    result = ws.teffects_psmatch(
        y[keep], d[keep], x[keep], estimand="atet", nneighbor=4
    )
    assert result.nobs == STATA_N
    assert result.treated + result.controls == STATA_N


@needs_nsw
def test_the_subset_still_has_enough_matches(nsw) -> None:
    """After dropping the offenders the estimate succeeds, so every match set is full."""
    y, d, x = nsw
    outside = _outside_marker(y, d, x)
    keep = ~outside
    result = ws.teffects_psmatch(
        y[keep], d[keep], x[keep], estimand="atet", nneighbor=4
    )
    assert result.matches_min >= 4
