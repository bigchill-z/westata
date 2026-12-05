"""The class must mirror the function exactly on `osample`.

After the refactor `osample` is a RESULT field, so no entry point may keep an `osample=` parameter:
a caller passing it would be silently ignored (R2.6). All three entry points must return the marker.
"""

from __future__ import annotations

import inspect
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


def test_no_entry_point_takes_an_osample_parameter() -> None:
    """It is a result field, not an option -- accepting it would be a no-op."""
    for label, signature in (
        ("teffects_psmatch", inspect.signature(ws.teffects_psmatch)),
        (
            "TreatmentEffectsPsmatch.__init__",
            inspect.signature(ws.TreatmentEffectsPsmatch.__init__),
        ),
        (
            "from_variables",
            inspect.signature(ws.TreatmentEffectsPsmatch.from_variables),
        ),
    ):
        assert "osample" not in signature.parameters, label


def test_the_result_type_carries_osample() -> None:
    assert "osample" in {field.name for field in __import__("dataclasses").fields(ws.PsmatchResults)}


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return frame


@needs_nsw
def test_all_three_entry_points_export_the_same_marker(nsw) -> None:
    frame = nsw
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)

    via_function = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    )
    via_constructor = ws.TreatmentEffectsPsmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    ).fit()
    via_factory = ws.TreatmentEffectsPsmatch.from_variables(
        "re78", "treat", frame, covariates=COV, estimand="atet", nneighbor=4,
        caliper=0.0135,
    ).fit()

    reference = np.asarray(via_function.osample)
    assert int(reference.sum()) == 34
    for other in (via_constructor, via_factory):
        marker = np.asarray(other.osample)
        assert marker.dtype == bool
        assert np.array_equal(marker, reference)


@needs_nsw
def test_passing_osample_is_an_error_not_a_silent_noop(nsw) -> None:
    frame = nsw
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    with pytest.raises(TypeError):
        ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
    with pytest.raises(TypeError):
        ws.TreatmentEffectsPsmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
