"""The osample marker is a RESULT FIELD, usable directly as a DataFrame column.

Replaces both earlier designs: the r(459) refusal and the exception payload, and the standalone
`psmatch_osample()` helper. Stata's two-step workflow now reads:

    result = ws.teffects_psmatch(..., caliper=0.0135)
    frame["outside"] = result.osample
    sub = frame.query("outside == 0")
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
        frame,
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_the_estimate_returns_and_exports_the_marker(nsw) -> None:
    """Stata refuses with r(459); here the estimate comes back with the marker attached."""
    _, y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    )
    marker = result.osample
    assert marker is not None
    assert marker.dtype == bool, "a mask must be boolean, or `~marker` is bitwise"
    assert int(marker.sum()) == 34
    assert int(marker[d == 1.0].sum()) == 10
    assert int(marker[d == 0.0].sum()) == 24


@needs_nsw
def test_the_marker_is_a_usable_mask(nsw) -> None:
    """`~marker` must be the complement, not a bitwise negation."""
    _, y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    )
    keep = ~result.osample
    assert keep.dtype == bool
    assert int(keep.sum()) == 411
    assert int(result.osample.sum()) + int(keep.sum()) == 445


@needs_nsw
def test_the_dataframe_workflow_reproduces_stata(nsw) -> None:
    """`frame["outside"] = result.osample` then `query("outside == 0")` == Stata's `if outside==0`."""
    frame, y, d, x = nsw
    first = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    )
    frame = frame.copy()
    frame["outside"] = first.osample.astype(int)

    sub = frame.query("outside == 0")
    assert len(sub) == 411

    second = ws.teffects_psmatch(
        sub["re78"].to_numpy(float),
        sub["treat"].to_numpy(float),
        sub[COV].to_numpy(float),
        estimand="atet",
        nneighbor=4,
    )
    assert second.nobs == 411
    assert float(second.atet) == pytest.approx(1697.0699928748, rel=1e-10)
    assert float(second.se) == pytest.approx(767.9970785940, rel=1e-10)


@needs_nsw
def test_no_caliper_marks_nobody(nsw) -> None:
    _, y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4)
    assert not np.asarray(result.osample).any()


@needs_nsw
def test_a_wide_caliper_marks_nobody(nsw) -> None:
    _, y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.5)
    assert not np.asarray(result.osample).any()


@needs_nsw
def test_the_marker_also_covers_pstolerance_violations(nsw) -> None:
    """Stata has ONE osample marker; both kinds of out-of-sample condition land in it."""
    _, y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand="ate", nneighbor=1, pstolerance=0.4
    )
    assert int(np.asarray(result.osample).sum()) > 0


def test_the_standalone_helper_is_gone() -> None:
    """It was replaced by the result field."""
    assert not hasattr(ws, "psmatch_osample")
