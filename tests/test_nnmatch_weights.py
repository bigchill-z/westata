"""``teffects nnmatch ..., [fw=]``: only fweight is allowed, and it expands the sample.

These tests drive the DEPRECATED ``TreatmentEffectsNnmatch`` alias, which now forwards
to ``NearestNeighbourMatching``: the fweight path moved there during consolidation, so
the numbers below are unchanged but ``.atet`` is read as ``.estimate``.

Audit 8.2 recorded ``fweight`` as missing on ``nnmatch``.

MEASURED on StataNow 19.5 (300 rows, two covariates, weights uniform on 1..3 summing to 606):

                            ATET          e(N)
    teffects nnmatch ... atet              .63771164     300
    ... [fw=w], atet                       .62412572     606
    ... [pw=w], atet                       r(101) pweights not allowed
    ... [aw=w], atet                       r(101) aweights not allowed

THE ASYMMETRY WITH ``teffects ipw`` IS THE REFERENCE'S, NOT AN OVERSIGHT: ``ipw`` accepts ``pweight`` and ``nnmatch``
does not. Smoothing that over here would have been a discrepancy in the other direction, so the refusal is
reproduced.

TWO FACTS THAT SHAPED THE IMPLEMENTATION:

  * ``e(N)`` BECOMES THE WEIGHT SUM (606 on a 300-row frame), the same signature of EXPANSION that ``ipw`` showed.
  * THE POINT ESTIMATE MOVES (.63771 -> .62413), and for a matching estimator the reason is stronger than reweighting:
    the expanded rows change WHICH CONTROLS ARE ELIGIBLE AS NEIGHBOURS. Passing weights into the distance calculation
    instead would leave the neighbour sets untouched and produce a different number from Stata's.

OURS: .63771164 / 300, .62412572 / 606, with pweight and aweight both refused.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.63771164, "weighted": 0.62412572, "n_plain": 300, "n_weighted": 606}


def _data(seed: int = 5501, n: int = 300):
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    t = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x1 - 0.3 * x2)))).astype(
        float
    )
    y = 1.0 + 0.5 * t + 0.4 * x1 + 0.2 * x2 + rng.normal(size=n)
    w = np.round(rng.uniform(1, 3, n))
    return y, t, np.column_stack([x1, x2]), w


def _fit(**kwargs):
    y, t, x, _ = _data()
    return ws.TreatmentEffectsNnmatch(y, t, x, estimand="atet", **kwargs).fit()


def _fit_weighted():
    y, t, x, w = _data()
    return ws.TreatmentEffectsNnmatch(
        y, t, x, weights=w, weight_type="fweight", estimand="atet"
    ).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    fitted = _fit()
    assert float(fitted.estimate) == pytest.approx(STATA["plain"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_plain"]


def test_fweight_is_accepted() -> None:
    """THE FEATURE: the constructor had no weight argument."""

    assert _fit_weighted() is not None


def test_fweight_matches_stata() -> None:
    fitted = _fit_weighted()
    assert float(fitted.estimate) == pytest.approx(STATA["weighted"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_weighted"]


def test_the_weights_change_the_point_estimate() -> None:
    """THE ASSERTION THAT CATCHES A DISTANCE-WEIGHTED IMPLEMENTATION: .63771 -> .62413. For a matching estimator the
    change comes from different NEIGHBOUR SETS, which a weights-only approach would leave untouched."""

    assert abs(float(_fit_weighted().estimate) - STATA["plain"]) > 1e-4


def test_the_reported_nobs_becomes_the_weight_sum() -> None:
    y, t, x, w = _data()
    fitted = ws.TreatmentEffectsNnmatch(
        y, t, x, weights=w, weight_type="fweight", estimand="atet"
    ).fit()
    assert int(fitted.nobs) == int(np.rint(w).astype(int).sum())


def test_pweight_is_refused_because_nnmatch_refuses_it() -> None:
    """MEASURED: r(101) pweights not allowed -- whereas `teffects ipw` ACCEPTS pweight. The asymmetry is the
    reference's."""

    y, t, x, w = _data()
    with pytest.raises(Exception, match="fweight|not allowed"):
        ws.TreatmentEffectsNnmatch(y, t, x, weights=w, weight_type="pweight").fit()


def test_aweight_is_refused() -> None:
    y, t, x, w = _data()
    with pytest.raises(Exception, match="fweight|not allowed"):
        ws.TreatmentEffectsNnmatch(y, t, x, weights=w, weight_type="aweight").fit()


def test_a_mis_sized_weight_vector_is_refused() -> None:
    y, t, x, _ = _data()
    with pytest.raises(Exception, match="weights|observations"):
        ws.TreatmentEffectsNnmatch(
            y, t, x, weights=np.ones(10), weight_type="fweight"
        ).fit()


def test_unit_weights_reproduce_the_plain_fit() -> None:
    y, t, x, _ = _data()
    fitted = ws.TreatmentEffectsNnmatch(
        y, t, x, weights=np.ones(y.size), weight_type="fweight", estimand="atet"
    ).fit()
    assert float(fitted.estimate) == pytest.approx(STATA["plain"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_plain"]
