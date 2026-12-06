"""Whiskers reach the weighted extremes, not a 1.5-IQR fence.

MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), raw control propensity score:

    q1 0.000013  q3 0.001847  IQR 0.001834  -> 1.5-IQR fence 0.004599
    max 0.488390

A fenced whisker stops at 0.004598, so the whole box and whisker collapse onto the axis -- which is
what the figure showed before this fix. Reference figure 15.7 runs the whisker to about 0.49. The
treated arm never exposed the difference because its fence (0.9419) already exceeds its maximum.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
CPS = r"D:\DeskBox\文件夹\计量经济学\python实现\data\cps_controls.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_data = pytest.mark.skipif(
    not pathlib.Path(DATA).exists() or not pathlib.Path(CPS).exists(),
    reason="the NSW/CPS data are not available",
)


@pytest.fixture(scope="module")
def res():
    import matplotlib

    matplotlib.use("Agg")

    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame = frame[frame["treat"] == 1].copy()
    frame = pd.concat(
        [frame, pd.read_stata(CPS, convert_categoricals=False)], ignore_index=True
    )
    return ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()


@needs_data
def test_the_whisker_stops_at_the_fence_not_the_maximum(res) -> None:
    """The fence is 0.004599 against a maximum of 0.488390 -- the gap is filled by points."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    control = ps[arm == 0.0]

    q1, q3 = np.percentile(control, 25), np.percentile(control, 75)
    fence = q3 + 1.5 * (q3 - q1)
    assert fence < 0.01, "the fence is expected to be tiny on this sample"

    figure, axes = ws.tebalance_box(res)
    # Vertical segments are the two whiskers, drawn at x = 0 (control) and x = 1 (treated).
    vertical = [
        line
        for line in axes[0].get_lines()
        if line.get_marker() in ("None", "", None)
        and len(line.get_ydata()) == 2
        and line.get_ydata()[0] != line.get_ydata()[1]
    ]
    assert vertical, "no whisker lines found"
    control_whiskers = [line for line in vertical if float(line.get_xdata()[0]) < 0.5]
    assert control_whiskers, "no control whisker found"
    top = max(float(max(line.get_ydata())) for line in control_whiskers)
    assert top < 0.01, "the control whisker ran past the fence"

    # The treated whisker does reach its maximum, because its fence lies above it.
    treated = [line for line in vertical if float(line.get_xdata()[0]) > 0.5]
    treated_top = max(float(max(line.get_ydata())) for line in treated)
    assert treated_top > 0.4


@needs_data
def test_the_outside_values_are_drawn_as_points(res) -> None:
    """They carry the vertical span: 2430 points reaching 0.488390."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    control = ps[arm == 0.0]
    q1, q3 = np.percentile(control, 25), np.percentile(control, 75)
    fence = q3 + 1.5 * (q3 - q1)
    outside = control[control > fence]
    assert outside.size > 1000
    assert outside.max() > 0.4

    figure, axes = ws.tebalance_box(res)
    marker_points = [
        line for line in axes[0].get_lines() if line.get_marker() not in ("None", "", None)
    ]
    assert marker_points, "outliers were not plotted"
    plotted = np.concatenate([np.asarray(line.get_ydata(), dtype=float) for line in marker_points])
    assert plotted.max() == pytest.approx(float(outside.max()), rel=1e-9)


@needs_data
def test_the_raw_panel_spans_the_full_range(res) -> None:
    figure, axes = ws.tebalance_box(res)
    everything = []
    for line in axes[0].get_lines():
        everything.extend(np.asarray(line.get_ydata(), dtype=float).ravel().tolist())
    assert max(everything) - min(everything) > 0.4


@needs_data
def test_the_matched_panel_keeps_both_boxes_visible(res) -> None:
    figure, axes = ws.tebalance_box(res)
    everything = []
    for line in axes[1].get_lines():
        everything.extend(np.asarray(line.get_ydata(), dtype=float).ravel().tolist())
    assert max(everything) - min(everything) > 0.4
