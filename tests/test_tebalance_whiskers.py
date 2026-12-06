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
def test_the_raw_control_whisker_reaches_the_maximum(res) -> None:
    """Before the fix it stopped at 0.0046, forty times too short."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    control = ps[arm == 0.0]

    q1, q3 = np.percentile(control, 25), np.percentile(control, 75)
    fence = q3 + 1.5 * (q3 - q1)
    assert fence < 0.01, "the fence is expected to be tiny on this sample"
    assert control.max() > 0.4

    # the drawn whisker must be the maximum, not the fence
    figure, axes = ws.tebalance_box(res)
    drawn = [value for line in axes[0].get_lines() for value in line.get_ydata()]
    assert max(drawn) == pytest.approx(float(control.max()), rel=1e-9)


@needs_data
def test_the_raw_panel_uses_the_full_vertical_span(res) -> None:
    figure, axes = ws.tebalance_box(res)
    drawn = [value for line in axes[0].get_lines() for value in line.get_ydata()]
    assert max(drawn) - min(drawn) > 0.4


@needs_data
def test_the_matched_panel_keeps_both_boxes_visible(res) -> None:
    figure, axes = ws.tebalance_box(res)
    drawn = [value for line in axes[1].get_lines() for value in line.get_ydata()]
    assert max(drawn) - min(drawn) > 0.4
