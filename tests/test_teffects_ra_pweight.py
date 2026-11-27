"""``teffects ra`` weights: fweight replicates, pweight rescales, and only e(N) separates them.

Audit 8.4 recorded the weight options. MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2):

    teffects ra (y x) (t), ate          .43407249   N 300
    teffects ra (y x) (t) [fw=w], ate   .41217576   N 395
    teffects ra (y x) (t) [pw=w], ate   .41217576   N 300

THE PAIR THAT MATTERS is [fw] and [pw]: identical estimates, different reported counts. Because the coefficient was
already right in rounds before this one, no assertion on the estimate could have shown that pweight was unsupported --
that is why the e(N) assertion below is the substantive one.

THIS IS THE FOURTH TIME this span has found an auxiliary field wrong while the headline number was right (margins'
gradient, bdecomp's weights, teffects ipw's e(N), and now this). The tests here check the count explicitly.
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
    if "fweight" in kwargs:
        kwargs["fweight"] = weights
    if "pweight" in kwargs:
        kwargs["pweight"] = weights
    return ws.TreatmentEffectsRa(outcome, treated, design, **kwargs).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    assert float(_fit().estimate) == pytest.approx(0.43407249, abs=1e-7)


def test_fweight_matches_stata_with_the_expanded_count() -> None:
    """MEASURED: .41217576 at N 395."""

    result = _fit(fweight=True)
    assert float(result.estimate) == pytest.approx(0.41217576, abs=1e-7)
    assert int(result.nobs) == 395


def test_pweight_matches_the_same_estimate() -> None:
    """MEASURED: .41217576 -- the same as fweight."""

    assert float(_fit(pweight=True).estimate) == pytest.approx(0.41217576, abs=1e-7)


def test_pweight_reports_the_ORIGINAL_count() -> None:
    """THE ASSERTION THAT CATCHES THE GAP: e(N) is 300, not the expanded 395. A pweight rescales; it does not
    replicate. Comparing coefficients cannot distinguish the two weight types."""

    assert int(_fit(pweight=True).nobs) == 300


def test_fweight_and_pweight_differ_only_in_nobs() -> None:
    frequency = _fit(fweight=True)
    probability = _fit(pweight=True)
    assert float(frequency.estimate) == pytest.approx(float(probability.estimate), abs=1e-12)
    assert int(frequency.nobs) != int(probability.nobs)


def test_weights_change_the_estimate() -> None:
    assert abs(float(_fit(fweight=True).estimate) - float(_fit().estimate)) > 1e-3


def test_supplying_both_weights_is_refused() -> None:
    """Two weight specs at once have no defined meaning; refusing is better than silently preferring one."""

    outcome, treated, design, weights = _data()
    with pytest.raises(Exception, match="either|both|weight"):
        ws.TreatmentEffectsRa(
            outcome, treated, design, fweight=weights, pweight=weights
        ).fit()


def test_a_weight_of_the_wrong_length_is_refused() -> None:
    outcome, treated, design, _ = _data()
    with pytest.raises(Exception, match="entries|observations"):
        ws.TreatmentEffectsRa(
            outcome, treated, design, pweight=np.ones(10)
        ).fit()


def test_a_negative_weight_is_refused() -> None:
    outcome, treated, design, weights = _data()
    bad = weights.copy()
    bad[0] = -1.0
    with pytest.raises(Exception, match="finite|negative"):
        ws.TreatmentEffectsRa(outcome, treated, design, pweight=bad).fit()


def test_the_estimate_is_unchanged_by_which_weight_type_carries_it() -> None:
    """A property the implementation relies on: fw and pw enter the same weighted fits."""

    assert float(_fit(fweight=True).estimate) == pytest.approx(
        float(_fit(pweight=True).estimate), abs=1e-12
    )
