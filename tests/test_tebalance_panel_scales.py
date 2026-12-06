"""Both panels of a balance plot must carry the same ticks, and both boxes must be drawn.

The user reported the Matched panel losing its control box. The data was never missing -- 415
controls carry positive weight -- but each panel had been autoscaled independently, so with the
Matched control subset pressed against zero its box collapsed to an invisible line and the two panels
showed different tick sets. The reference Stata figures share one scale.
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
def res():
    import matplotlib

    matplotlib.use("Agg")

    frame = pd.read_stata(DATA, convert_categoricals=False)
    return ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()


@needs_nsw
def test_both_panels_contain_a_control_series(res) -> None:
    for function in (ws.tebalance_box, ws.tebalance_density):
        data = function(res, plot=False)
        raw_control, raw_treated = data["panels"]["Raw"]
        matched_control, matched_treated = data["panels"]["Matched"]
        assert raw_control.size > 0 and raw_treated.size > 0
        assert matched_control.size > 0, function.__name__
        assert matched_treated.size == raw_treated.size


@needs_nsw
def test_the_box_panels_share_one_y_scale(res) -> None:
    figure, axes = ws.tebalance_box(res)
    first, second = (axis.get_ylim() for axis in axes)
    assert first == pytest.approx(second, rel=1e-12)
    assert list(axes[0].get_yticks()) == pytest.approx(list(axes[1].get_yticks()))


@needs_nsw
def test_the_density_panels_share_both_scales(res) -> None:
    figure, axes = ws.tebalance_density(res)
    xs = [axis.get_xlim() for axis in axes]
    ys = [axis.get_ylim() for axis in axes]
    assert xs[0] == pytest.approx(xs[1], rel=1e-12)
    assert ys[0] == pytest.approx(ys[1], rel=1e-12)


@needs_nsw
def test_the_matched_control_is_drawn_above_the_floor(res) -> None:
    """Its mean must be inside the shared y range, not squashed onto the axis."""
    figure, axes = ws.tebalance_box(res)
    data = ws.tebalance_box(res, plot=False)
    matched_control, _ = data["panels"]["Matched"]
    low, high = axes[1].get_ylim()
    assert low <= float(matched_control.mean()) <= high
    assert float(np.ptp(matched_control)) > 0.0
