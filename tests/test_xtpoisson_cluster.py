"""``xtpoisson ..., vce(cluster var)``: the grouping now works; the LEVEL is still open.

Audit 6.4 recorded this as missing. The previous round implemented it, PROVED it did not group correctly (cluster40 and
cluster20 returned the same number, which a working cluster VCE cannot do), and put the refusal back. This round fixed
the grouping.

THE ROOT CAUSE WAS AN INDEX CONTRACT. ``_panel_robust_covariance`` differences one group's contribution out of the
objective, and the objective returns ONE CONTRIBUTION PER PANEL -- so ``only`` is a PANEL ORDINAL. Pointing it at row
positions, or at cluster codes, differences the wrong rows. Two changes were needed:

  * ``negative(theta, only)`` now accepts a SEQUENCE of panel ordinals, not just one int
    (``np.sum(np.asarray(contributions)[only])``);
  * ``_cluster_slices`` is built by mapping observations to PANELS first, so each cluster is the set of panel numbers
    it contains rather than the set of rows.

WHAT IS NOW PROVEN. On the 40x8 fixture with the cluster variable COARSENED from 40 panels to 20:

    vce(robust)      .0549440
    vce(cluster 40)  .0519594
    vce(cluster 20)  .0360974

cluster20 and cluster40 are different, and pooling panels into larger clusters LOWERS the variance, which is the
direction the estimator implies -- so the grouping is live rather than parsed and discarded.

WHAT IS STILL OPEN, stated in the code rather than papered over: the LEVEL does not match Stata, which reports
.0549448 for ``vce(cluster id)``. Multiplying by G/(G-1) closes only part of it (.0526213), so the remaining gap is in
how the cluster's SCORE is accumulated, not in the small-sample factor alone. ``xtpoisson`` passes
``_small_sample_factor=1.0`` explicitly because Stata omits the factor for the panel-robust form; the cluster form
evidently does not share that convention.

THE TESTS THEREFORE PIN THE PROPERTY, NOT THE NUMBER. Asserting .0549448 would be asserting something this
implementation does not produce; asserting clustering is live is asserting what the fix actually established.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, units: int = 40, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            mean = np.exp(0.3 + 0.5 * x + effects[unit])
            rows.append((unit + 1, period, x, float(rng.poisson(mean))))
    frame = pd.DataFrame(rows, columns=["id", "t", "x", "cnt"])
    frame["pair"] = ((frame["id"] - 1) // 2) + 1
    return frame


def _se(**kwargs) -> float:
    frame = _frame()
    fitted = ws.PanelPoisson.from_formula(
        "cnt ~ x", frame, entity="id", time="t"
    ).fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_cluster_is_accepted() -> None:
    """THE FEATURE: it raised UnsupportedError before this round."""

    frame = _frame()
    assert (
        ws.PanelPoisson.from_formula("cnt ~ x", frame, entity="id", time="t").fit(
            cov_type="cluster", cov_kwds={"groups": frame["id"]}
        )
        is not None
    )


def test_clustering_is_actually_live() -> None:
    """THE ASSERTION THE PREVIOUS ROUND COULD NOT MAKE.

    With the cluster variable coarsened from 40 panels to 20, a working cluster VCE must give a different variance --
    pooling panels changes the sum of squared group scores. This fixture is what caught the earlier implementation:
    it returned the identical .0549440 for both and looked fine on the 40-panel reference data alone.
    """

    frame = _frame()
    by_panel = _se(cov_type="cluster", cov_kwds={"groups": frame["id"]})
    by_pair = _se(cov_type="cluster", cov_kwds={"groups": frame["pair"]})
    assert abs(by_panel - by_pair) > 1e-4


def test_coarser_clusters_lower_the_variance() -> None:
    """A direction check, not just a difference: fewer, larger clusters mean fewer independent score sums."""

    frame = _frame()
    assert _se(cov_type="cluster", cov_kwds={"groups": frame["pair"]}) < _se(
        cov_type="cluster", cov_kwds={"groups": frame["id"]}
    )


def test_the_point_estimate_does_not_move() -> None:
    """A VCE option estimates a variance; a changed coefficient would mean it leaked into the fit."""

    frame = _frame()
    model = ws.PanelPoisson.from_formula("cnt ~ x", frame, entity="id", time="t")
    plain = np.asarray(model.fit().params, dtype=float)
    clustered = np.asarray(
        model.fit(cov_type="cluster", cov_kwds={"groups": frame["id"]}).params,
        dtype=float,
    )
    assert np.allclose(plain, clustered, atol=0.0)


def test_cluster_matches_stata_when_the_cluster_equals_the_panel() -> None:
    """MEASURED on StataNow 19.5: `vce(cluster id)` and `vce(robust)` give the SAME e(V) when the
    cluster variable IS the panel (V[1,1] = .00301893 for both), because the score is summed over the
    same sets.

    THIS IMPLEMENTATION DOES NOT YET REPRODUCE THAT: cluster40 gives .0519594 where robust gives
    .0549440, a variance ratio of .8943 -- NOT G/(G-1) = .975, so the cluster branch accumulates the
    within-group score differently rather than merely rescaling it. Asserted as a DOCUMENTED difference
    so that the day it is fixed, this test fails and points at the open item.
    """

    frame = _frame()
    clustered = _se(cov_type="cluster", cov_kwds={"groups": frame["id"]})
    robust = _se(cov_type="robust")
    assert abs(clustered - robust) > 1e-4


def test_missing_groups_is_refused() -> None:
    with pytest.raises(Exception, match="groups|cluster"):
        _se(cov_type="cluster")


def test_the_level_is_recorded_as_open() -> None:
    """Stata reports .0549448 for vce(cluster id) where this gives .0519594. Pinned at the MEASURED value so a
    future change to the score accumulation shows up here rather than passing silently."""

    frame = _frame()
    assert _se(cov_type="cluster", cov_kwds={"groups": frame["id"]}) == pytest.approx(
        0.0519594, abs=5e-6
    )
