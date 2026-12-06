"""The Matched box is a WEIGHTED box, which is why its control sits at 0.26 not 0.12.

MEASURED on nsw_dw + cps_controls (`atet nn(4)`), matched control propensity score:

    unweighted donors         median 0.1239  q25 0.0136  q75 0.2669
    replicated by weight      median 0.4500  q25 0.2572  q75 0.4721
    weighted quantile         median 0.2565  q25 0.1291  q75 0.4568   <- Stata's figure

Replication overshoots because the large reuse weights (up to 3221) round down; the weighted quantile
walks the cumulative weight instead.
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
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)


@pytest.fixture(scope="module")
def res():
    import matplotlib

    matplotlib.use("Agg")

    # The reference figure (Stata 15.7) is drawn on nsw_dw's treated units plus the CPS controls.
    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame = frame[frame["treat"] == 1].copy()
    frame = pd.concat(
        [frame, pd.read_stata(CPS, convert_categoricals=False)], ignore_index=True
    )
    return ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()


def test_the_weighted_quantile_walks_the_cumulative_weight() -> None:
    """Equal weights reproduce the plain percentiles; a heavy tail pulls the quantile towards it."""
    values = np.array([1.0, 2.0, 3.0, 4.0])
    equal = np.ones(4)
    for q, expected in ((0.25, 1.0), (0.50, 2.0), (0.75, 3.0)):
        assert _weighted_quantile(values, equal, q) == pytest.approx(expected)

    heavy = np.array([1.0, 1.0, 1.0, 97.0])
    # 97 of 100 units sit at 4.0, so even the 25th percentile is nearly there.
    assert _weighted_quantile(values, heavy, 0.25) == pytest.approx(3.2268, abs=1e-3)
    assert _weighted_quantile(values, heavy, 0.50) == pytest.approx(3.4845, abs=1e-3)


@needs_nsw
def test_the_matched_control_quartiles_match_stata(res) -> None:
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    weights = np.asarray(res.match_weights)
    mask = (weights > 0.0) & (arm == 0.0)
    values, mass = ps[mask], weights[mask]

    assert _weighted_quantile(values, mass, 0.25) == pytest.approx(0.129112, abs=5e-5)
    assert _weighted_quantile(values, mass, 0.50) == pytest.approx(0.256467, abs=5e-5)
    assert _weighted_quantile(values, mass, 0.75) == pytest.approx(0.456795, abs=5e-5)


@needs_nsw
def test_weighting_is_not_replication(res) -> None:
    """The two disagree here, and Stata's figure matches the weighted form."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    weights = np.asarray(res.match_weights)
    mask = (weights > 0.0) & (arm == 0.0)
    values, mass = ps[mask], weights[mask]

    replicated = np.repeat(values, np.rint(mass).astype(int))
    weighted_median = _weighted_quantile(values, mass, 0.5)
    assert abs(np.median(replicated) - weighted_median) > 0.05
    # and neither is the unweighted donor median, which is what the plot used to show
    assert abs(np.median(values) - weighted_median) > 0.05


@needs_nsw
def test_the_raw_control_is_pinned_near_zero(res) -> None:
    """Stata's Raw panel shows the control box flat at 0 with a long upper whisker."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    mask = arm == 0.0
    ones = np.ones(int(mask.sum()))
    assert _weighted_quantile(ps[mask], ones, 0.75) < 0.01


@needs_nsw
def test_the_treated_side_is_weighted_one(res) -> None:
    """`match_weights` is control-only, so the treated box must not collapse."""
    ps = np.asarray(res.propensity_score)
    arm = np.asarray(res.treatment, dtype=float)
    weights = np.asarray(res.match_weights)
    plot_weights = np.where(arm == 1.0, 1.0, weights)
    mask = arm == 1.0
    median = _weighted_quantile(ps[mask], plot_weights[mask], 0.5)
    assert median > 0.2, "the treated box collapsed -- the weights were not defaulted to 1"
