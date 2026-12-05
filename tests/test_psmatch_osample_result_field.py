"""The caliper shortfall WARNS with Stata's text but does not raise."""

from __future__ import annotations

import pathlib
import warnings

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
def test_the_shortfall_warns_with_stata_wording_and_does_not_raise(nsw) -> None:
    """The message is Stata's; the estimate still comes back."""
    y, d, x = nsw
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
        )

    messages = [str(item.message) for item in caught]
    matching = [m for m in messages if "34 observations" in m]
    assert matching, messages
    text = matching[0]
    assert "fewer than 4 propensity-score matches within caliper 0.0135" in text
    assert "result.osample" in text
    assert "r(459)" in text

    # No exception: the estimate is returned.
    assert float(result.atet) == pytest.approx(2412.88412, rel=1e-6)


@needs_nsw
def test_the_marker_is_on_the_result(nsw) -> None:
    y, d, x = nsw
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.0135)
    marker = np.asarray(result.osample)
    assert marker.dtype == bool
    assert int(marker.sum()) == 34
    assert int(marker[d == 1.0].sum()) == 10
    assert int(marker[d == 0.0].sum()) == 24


@needs_nsw
def test_a_sufficient_caliper_warns_about_nothing(nsw) -> None:
    y, d, x = nsw
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.5)
    assert not [w for w in caught if "fewer than" in str(w.message)]
    assert not np.asarray(result.osample).any()


@needs_nsw
def test_the_marker_supports_the_if_workflow(nsw) -> None:
    """`result.osample` -> mask -> refit reproduces Stata's `if outside==0`."""
    y, d, x = nsw
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        first = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.0135)
    keep = ~np.asarray(first.osample)
    assert int(keep.sum()) == 411

    second = ws.teffects_psmatch(y[keep], d[keep], x[keep], estimand="atet", nneighbor=4)
    assert float(second.atet) == pytest.approx(1697.0699928748, rel=1e-10)
    assert float(second.se) == pytest.approx(767.9970785940, rel=1e-10)


def test_no_entry_point_takes_an_osample_parameter() -> None:
    """It is a result field, not an option -- nothing to pass."""
    import inspect

    for label, signature in (
        ("teffects_psmatch", inspect.signature(ws.teffects_psmatch)),
        ("__init__", inspect.signature(ws.TreatmentEffectsPsmatch.__init__)),
        ("from_variables", inspect.signature(ws.TreatmentEffectsPsmatch.from_variables)),
    ):
        assert "osample" not in signature.parameters, label
