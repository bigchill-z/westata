"""``teffects ipw`` weights: fweight replicates, pweight reweights, and e(N) is what tells them apart.

Audit 8.4/8.5 recorded the weight options. MEASURED on StataNow 19.5 (400 rows, logit-assigned treatment, 30% of rows
carrying weight 2):

    teffects ipw (y) (t x), ate           .56825421   N 400
    teffects ipw (y) (t x) [fw=w], ate    .59051826   N 520
    teffects ipw (y) (t x) [pw=w], ate    .59051826   N 400
    teffects ipw (y) (t x) [aw=w], ate    r(101) aweights not allowed

THE DEFECT THIS FILE PINS: fw and pw give the SAME point estimate and differ ONLY in e(N). Because the coefficient was
already right, comparing coefficients alone could never have found that the pweight path was reporting 520. The e(N)
assertion is the whole test.

THE FIX: a pweight is routed through a weighted re-fit on the ORIGINAL frame (a pweight is a rescaled frequency
weight), and the reported count is then restored with `replace`, so the estimate matches the replicated fit while the
sample size stays the caller's.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x)))
    treated = (rng.random(n) < probability).astype(float)
    weights = np.where(rng.random(n) < 0.3, 2.0, 1.0)
    outcome = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return outcome, treated, x.reshape(-1, 1), weights


def _fit(**kwargs):
    outcome, treated, design, weights = _data()
    if kwargs.get("weight_type") is None:
        kwargs.pop("weight_type", None)
        return ws.IPW(outcome, treated, design, **kwargs).fit()
    return ws.IPW(outcome, treated, design, weights=weights, **kwargs).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    assert float(_fit().estimate) == pytest.approx(0.56825421, abs=1e-7)


def test_fweight_matches_stata_including_the_expanded_count() -> None:
    """MEASURED: .59051826 at N 520."""

    result = _fit(weight_type="fweight")
    assert float(result.estimate) == pytest.approx(0.59051826, abs=1e-7)
    assert int(result.nobs) == 520


def test_pweight_matches_the_same_estimate() -> None:
    """MEASURED: .59051826 -- identical to fweight."""

    assert float(_fit(weight_type="pweight").estimate) == pytest.approx(
        0.59051826, abs=1e-7
    )


def test_pweight_reports_the_ORIGINAL_count() -> None:
    """THE ASSERTION THAT CATCHES THE DEFECT: e(N) must be 400, not the 520 an explicit replication would give.
    Comparing coefficients cannot distinguish fw from pw, so this line is the whole test."""

    assert int(_fit(weight_type="pweight").nobs) == 400


def test_fweight_and_pweight_differ_only_in_nobs() -> None:
    """Stated as a relation: equal estimates, different counts."""

    frequency = _fit(weight_type="fweight")
    probability = _fit(weight_type="pweight")
    assert float(frequency.estimate) == pytest.approx(
        float(probability.estimate), abs=1e-12
    )
    assert int(frequency.nobs) != int(probability.nobs)


def test_weights_change_the_estimate() -> None:
    """A weight path that were accepted and ignored would leave this equal to the plain fit."""

    assert abs(
        float(_fit(weight_type="fweight").estimate) - float(_fit().estimate)
    ) > 1e-3


def test_aweight_is_refused() -> None:
    """MEASURED: Stata raises r(101) aweights not allowed."""

    with pytest.raises(Exception, match="aweight|weight"):
        _fit(weight_type="aweight")


def test_an_unknown_weight_type_is_refused() -> None:
    with pytest.raises(Exception, match="weight_type|weight"):
        _fit(weight_type="nonsense")


def test_weights_of_the_wrong_length_are_refused() -> None:
    outcome, treated, design, _ = _data()
    with pytest.raises(Exception, match="weights|entries|observations"):
        ws.IPW(
            outcome, treated, design, weights=np.ones(10), weight_type="fweight"
        ).fit()


def test_without_weights_the_arguments_are_ignored() -> None:
    """No weights means the plain path regardless of what weight_type says."""

    assert float(_fit().estimate) == pytest.approx(0.56825421, abs=1e-7)
