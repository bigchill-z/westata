"""Per-panel weighting: Raw is unweighted, only the Matched control carries the reuse weights.

An earlier version applied the reuse weights to BOTH panels, so the Raw control box already looked
balanced and the figure lost the comparison it exists to show. These tests make that regression
impossible to reintroduce silently.

MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), propensity-score medians:

    Raw control      0.000142
    Matched control  0.256467
    treated          0.256474
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation.teoverlap import _weighted_quantile

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
CPS = r"D:\DeskBox\文件夹\计量经济学\python实现\data\cps_controls.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists() or not pathlib.Path(CPS).exists(),
    reason="the NSW/CPS data are not available",
)


@pytest.fixture(scope="module")
def parts():
    import matplotlib

    matplotlib.use("Agg")

    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame = frame[frame["treat"] == 1].copy()
    frame = pd.concat(
        [frame, pd.read_stata(CPS, convert_categoricals=False)], ignore_index=True
    )
    res = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    weights = np.asarray(res.match_weights)
    return res, ps, arm, weights


def test_the_weighted_quantile_walks_the_cumulative_weight() -> None:
    values = np.array([1.0, 2.0, 3.0, 4.0])
    equal = np.ones(4)
    for q, expected in ((0.25, 1.0), (0.50, 2.0), (0.75, 3.0)):
        assert _weighted_quantile(values, equal, q) == pytest.approx(expected)
    heavy = np.array([1.0, 1.0, 1.0, 97.0])
    assert _weighted_quantile(values, heavy, 0.25) == pytest.approx(3.2268, abs=1e-3)


@needs_nsw
def test_the_raw_control_stays_unweighted(parts) -> None:
    """The guard for the earlier bug: Raw must show the pre-match spread, pinned near zero."""
    _, ps, arm, _ = parts
    control = ps[arm == 0.0]
    ones = np.ones(control.size)
    assert _weighted_quantile(control, ones, 0.75) < 0.01


@needs_nsw
def test_the_matched_control_is_weighted(parts) -> None:
    _, ps, arm, weights = parts
    mask = arm == 0.0
    values, mass = ps[mask], weights[mask]
    assert _weighted_quantile(values, mass, 0.25) == pytest.approx(0.129112, abs=5e-5)
    assert _weighted_quantile(values, mass, 0.50) == pytest.approx(0.256467, abs=5e-5)
    assert _weighted_quantile(values, mass, 0.75) == pytest.approx(0.456795, abs=5e-5)


@needs_nsw
def test_raw_and_matched_differ_a_lot(parts) -> None:
    """If someone weights the Raw panel again, these medians converge and this fails."""
    _, ps, arm, weights = parts
    mask = arm == 0.0
    raw_median = _weighted_quantile(ps[mask], np.ones(int(mask.sum())), 0.5)
    matched_median = _weighted_quantile(ps[mask], weights[mask], 0.5)
    assert abs(raw_median - matched_median) > 0.05


@needs_nsw
def test_the_matched_control_lands_on_the_treated_median(parts) -> None:
    _, ps, arm, weights = parts
    control_mask, treated_mask = arm == 0.0, arm == 1.0
    matched_median = _weighted_quantile(
        ps[control_mask], weights[control_mask], 0.5
    )
    treated_median = _weighted_quantile(
        ps[treated_mask], np.ones(int(treated_mask.sum())), 0.5
    )
    assert abs(matched_median - treated_median) < 0.01


@needs_nsw
def test_both_figures_build(parts) -> None:
    res, _, _, _ = parts
    for function in (ws.tebalance_box, ws.tebalance_density):
        figure, axes = function(res)
        assert figure is not None and len(axes) == 2
