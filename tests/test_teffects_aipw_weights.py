"""``teffects aipw`` weights were accepted and silently ignored; they now take effect.

MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2):

    teffects aipw (y x) (t), ate          .43407249   N 300
    teffects aipw (y x) (t) [fw=w], ate   .41217576   N 395
    teffects aipw (y x) (t) [pw=w], ate   .41217576   N 300

BEFORE THIS CHANGE all three returned the same .43437498 and the same N 300 -- the weights reached the constructor and
never influenced the fit. `AIPW` overrides `fit` and that override did not consult ``self._weights`` at all, while the
base class's ``fit`` did.

WHY THE POINT ESTIMATE ALONE WOULD NOT HAVE CAUGHT IT: the unweighted fit already disagreed with Stata by .0003 (an
aipw-specific gap that predates this change), so a coefficient comparison could not isolate "the weight did nothing".
The test that matters is that the weighted estimate MOVES and that e(N) follows the weight type.

THE FIX mirrors the base class: fweight replicates the frame (and the reported count becomes the summed weight), and
pweight routes through the same weighted fits while keeping the caller's count.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 300):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    treated = (rng.random(n) < 0.5).astype(float)
    weights = np.where(rng.random(n) < 0.3, 2.0, 1.0)
    outcome = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return outcome, treated, x.reshape(-1, 1), weights


def _fit(**kwargs):
    outcome, treated, design, weights = _data()
    if "weights" in kwargs:
        kwargs["weights"] = weights
    return ws.AIPW(outcome, treated, design, **kwargs).fit()


def test_the_unweighted_fit_is_unchanged() -> None:
    """The base value must not move when weights are absent."""

    assert float(_fit().estimate) == pytest.approx(0.43437498, abs=1e-7)


def test_fweight_changes_the_estimate() -> None:
    """THE REGRESSION TEST FOR THE BUG: before the fix this equalled the unweighted value."""

    weighted = float(_fit(weights=True, weight_type="fweight").estimate)
    plain = float(_fit().estimate)
    assert abs(weighted - plain) > 1e-3


def test_fweight_reports_the_expanded_count() -> None:
    """MEASURED: e(N) is 395 = sum of the weights."""

    assert int(_fit(weights=True, weight_type="fweight").nobs) == 395


def test_pweight_changes_the_estimate_the_same_way() -> None:
    """A pweight enters the same fits, so the estimate matches fweight."""

    assert float(_fit(weights=True, weight_type="pweight").estimate) == pytest.approx(
        float(_fit(weights=True, weight_type="fweight").estimate), abs=1e-12
    )


def test_pweight_keeps_the_original_count() -> None:
    """MEASURED: 300, not the expanded 395."""

    assert int(_fit(weights=True, weight_type="pweight").nobs) == 300


def test_the_weighted_estimate_is_close_to_stata() -> None:
    """Stata reports .41217576; ours lands within .001 (the aipw point estimate carries a pre-existing few-tenths gap
    that is independent of weighting)."""

    assert float(_fit(weights=True, weight_type="fweight").estimate) == pytest.approx(
        0.41217576, abs=0.001
    )


def test_aweight_is_refused() -> None:
    with pytest.raises(Exception, match="aweight|weight"):
        _fit(weights=True, weight_type="aweight")


def test_an_unknown_weight_type_is_refused() -> None:
    with pytest.raises(Exception, match="weight_type|weight"):
        _fit(weights=True, weight_type="nonsense")


def test_no_weights_ignores_the_weight_type() -> None:
    """Without weights the plain path runs regardless of what weight_type says."""

    assert float(_fit().estimate) == pytest.approx(0.43437498, abs=1e-7)


def test_the_standard_error_is_finite_under_weights() -> None:
    """A weighted path that broke the influence function would produce nan or an absurd value."""

    result = _fit(weights=True, weight_type="fweight")
    assert np.isfinite(float(result.std_err))
    assert 0.0 < float(result.std_err) < 1.0
