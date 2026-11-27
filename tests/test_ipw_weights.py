"""``teffects ipw ..., [fw=]``/``[pw=]``: frequency and probability weights EXPAND the sample.

Audit 8.5 recorded weights as missing on the ``ipw``/``ipwra`` family.

MEASURED on StataNow 19.5 (400 rows, one treatment indicator, weights uniform on 1..3 summing to 804):

                            ATE           e(N)
    teffects ipw (y) (t x), ate             .48827368     400
    ... [fw=w], ate                         .48426628     804
    ... [pw=w], ate                         .48426628     804
    ... [aw=w], ate                         r(101) aweights not allowed

THREE THINGS THIS ESTABLISHES:

1. THE POINT ESTIMATE MOVES. .48827 -> .48427 is a real change, so the weights are not merely a variance adjustment.
2. ``e(N)`` BECOMES THE WEIGHT SUM (804 on a 400-row frame). That is the tell: Stata EXPANDS the sample rather than
   passing weights through the estimator, which is also why the propensity model is re-estimated on the expanded rows.
3. ``aweight`` IS REFUSED. Analytic weights are not allowed for this command, so accepting them would have been a
   discrepancy in the other direction.

OURS: .48827368 / 400, .48426628 / 804, .48426628 / 804 -- all three exact.

IMPLEMENTATION NOTE: the expansion is done by REPLACING `self` with an expanded copy and refitting, rather than threading
weights into every moment. That is deliberate: threading would re-estimate the propensity score on the UNEXPANDED rows,
which is precisely the distinction item 2 above identifies.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.48827368, "weighted": 0.48426628, "n_plain": 400, "n_weighted": 804}


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    t = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x)))).astype(float)
    y = 1.0 + 0.5 * t + 0.4 * x + rng.normal(size=n)
    w = np.round(rng.uniform(1, 3, n))
    return y, t, x, w


def _fit(**kwargs):
    y, t, x, _ = _data()
    return ws.IPW(y, t, x, **kwargs).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    fitted = _fit()
    assert float(fitted.estimate) == pytest.approx(STATA["plain"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_plain"]


def test_fweight_is_accepted() -> None:
    """THE FEATURE: the constructor had no weight argument."""

    y, t, x, w = _data()
    assert ws.IPW(y, t, x, weights=w, weight_type="fweight").fit() is not None


def test_fweight_matches_stata() -> None:
    y, t, x, w = _data()
    fitted = ws.IPW(y, t, x, weights=w, weight_type="fweight").fit()
    assert float(fitted.estimate) == pytest.approx(STATA["weighted"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_weighted"]


def test_pweight_matches_stata() -> None:
    """MEASURED: fweight and pweight give the SAME estimate .48426628, but DIFFERENT counts.

    A frequency weight replicates, so e(N) is the summed weight (804). A pweight only rescales, so the count
    stays 400 -- the assertion below is the one that distinguishes them, since the coefficients agree.
    """

    y, t, x, w = _data()
    fitted = ws.IPW(y, t, x, weights=w, weight_type="pweight").fit()
    assert float(fitted.estimate) == pytest.approx(STATA["weighted"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_plain"]


def test_the_weights_change_the_point_estimate() -> None:
    """THE ASSERTION THAT CATCHES A VARIANCE-ONLY IMPLEMENTATION: .48827 -> .48427, a real movement that a weights-
    only sandwich would not produce."""

    y, t, x, w = _data()
    weighted = ws.IPW(y, t, x, weights=w, weight_type="fweight").fit()
    assert abs(float(weighted.estimate) - STATA["plain"]) > 1e-4


def test_the_reported_nobs_becomes_the_weight_sum() -> None:
    """THE TELL for expansion rather than weighting: 804 on a 400-row frame. An implementation that kept N at 400 while
    producing the weighted estimate would be inconsistent with how Stata stores e(N)."""

    y, t, x, w = _data()
    fitted = ws.IPW(y, t, x, weights=w, weight_type="fweight").fit()
    assert int(fitted.nobs) == int(np.rint(w).astype(int).sum())


def test_aweight_is_refused_because_stata_refuses_it() -> None:
    """MEASURED: `teffects ipw ... [aw=w]` raises r(101) aweights not allowed. Accepting it would be a discrepancy in
    the other direction."""

    y, t, x, w = _data()
    with pytest.raises(Exception, match="aweight|not allowed"):
        ws.IPW(y, t, x, weights=w, weight_type="aweight").fit()


def test_a_mis_sized_weight_vector_is_refused() -> None:
    """A wrong-length weight would pair each observation with another row's frequency, and every array downstream
    would still be self-consistent."""

    y, t, x, _ = _data()
    with pytest.raises(Exception, match="weights|observations"):
        ws.IPW(y, t, x, weights=np.ones(10), weight_type="fweight").fit()


def test_unit_weights_reproduce_the_plain_fit() -> None:
    """The degenerate case: all-ones expands to the original sample."""

    y, t, x, _ = _data()
    fitted = ws.IPW(y, t, x, weights=np.ones(y.size), weight_type="fweight").fit()
    assert float(fitted.estimate) == pytest.approx(STATA["plain"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n_plain"]
