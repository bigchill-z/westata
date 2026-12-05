"""Tests for the direct `psmatch_osample()` helper.

The helper exists so the marker does not have to be dug out of an exception. It must agree exactly
with what the estimator writes into the error, and with Stata.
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


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_helper_returns_the_marker_without_raising(nsw) -> None:
    """Stata's 34: 10 treated + 24 controls, reached with no try/except."""
    y, d, x = nsw
    outside = ws.psmatch_osample(y, d, x, nneighbor=4, caliper=0.0135, estimand="atet")
    assert outside.dtype == bool
    assert outside.shape == (445,)
    assert int(outside.sum()) == 34
    assert int(outside[d == 1.0].sum()) == 10
    assert int(outside[d == 0.0].sum()) == 24


@needs_nsw
def test_helper_agrees_with_the_estimators_error_payload(nsw) -> None:
    y, d, x = nsw
    via_helper = ws.psmatch_osample(
        y, d, x, nneighbor=4, caliper=0.0135, estimand="atet"
    )
    with pytest.raises(Exception) as caught:
        ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
    assert np.array_equal(via_helper, np.asarray(caught.value.out_of_sample))


@needs_nsw
def test_the_helper_then_subset_reproduces_stata(nsw) -> None:
    """`teffects psmatch (...) if outside==0, atet nn(4)` -> 1697.0699928748 / 767.9970785940 / 411."""
    y, d, x = nsw
    keep = ~ws.psmatch_osample(y, d, x, nneighbor=4, caliper=0.0135, estimand="atet")
    result = ws.teffects_psmatch(
        y[keep], d[keep], x[keep], estimand="atet", nneighbor=4
    )
    assert result.nobs == 411
    assert float(result.atet) == pytest.approx(1697.0699928748, rel=1e-10)
    assert float(result.se) == pytest.approx(767.9970785940, rel=1e-10)


@needs_nsw
def test_no_caliper_means_nobody_is_outside(nsw) -> None:
    """Stata never raises without a caliper, so the mask must be all False."""
    y, d, x = nsw
    outside = ws.psmatch_osample(y, d, x, nneighbor=4, estimand="atet")
    assert not outside.any()


@needs_nsw
def test_a_wide_caliper_also_marks_nobody(nsw) -> None:
    y, d, x = nsw
    outside = ws.psmatch_osample(y, d, x, nneighbor=4, caliper=0.5, estimand="atet")
    assert not outside.any()


@needs_nsw
def test_the_helper_respects_nneighbor(nsw) -> None:
    """A larger nn makes more observations short, so the mask must grow."""
    y, d, x = nsw
    one = ws.psmatch_osample(y, d, x, nneighbor=1, caliper=0.0135, estimand="atet")
    four = ws.psmatch_osample(y, d, x, nneighbor=4, caliper=0.0135, estimand="atet")
    assert int(one.sum()) < int(four.sum())
