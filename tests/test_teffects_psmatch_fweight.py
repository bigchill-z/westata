"""``teffects psmatch`` fweight: frequency weights replicate the sample, and e(N) follows.

Audit 8.3 recorded fweight as missing. MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2):

    teffects psmatch (y) (t x), ate          .46835226   N 300
    teffects psmatch (y) (t x) [fw=w], ate   .45986913   N 395
    teffects psmatch (y) (t x) [pw=w], ate   r(101) pweights not allowed

PSMATCH ACCEPTS ONLY FREQUENCY WEIGHTS -- Stata refuses pweights outright, so this implementation takes `fweight=` and
nothing else rather than offering a weight_type it would have to reject.

THE COUNT IS PART OF THE RESULT: the weighted fit reports 395, the summed weight, because a frequency weight
replicates observations. That is the field a coefficient-only comparison would miss.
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
    return ws.TreatmentEffectsPsmatch(outcome, treated, design, **kwargs).fit()


def test_the_unweighted_estimate_matches_stata() -> None:
    assert float(_fit().ate) == pytest.approx(0.46835226, abs=1e-7)


def test_fweight_matches_stata() -> None:
    """MEASURED: .45986913."""

    assert float(_fit(fweight=True).ate) == pytest.approx(0.45986913, abs=1e-7)


def test_fweight_reports_the_expanded_count() -> None:
    """MEASURED: e(N) is 395, the summed frequency weight."""

    assert int(_fit(fweight=True).nobs) == 395


def test_the_unweighted_count_is_the_row_count() -> None:
    assert int(_fit().nobs) == 300


def test_fweight_changes_the_estimate() -> None:
    """A weight accepted and ignored would leave this equal to the plain fit."""

    assert abs(float(_fit(fweight=True).ate) - float(_fit().ate)) > 1e-3


def test_a_weight_of_the_wrong_length_is_refused() -> None:
    outcome, treated, design, _ = _data()
    with pytest.raises(Exception, match="entries|observations"):
        ws.TreatmentEffectsPsmatch(
            outcome, treated, design, fweight=np.ones(10)
        ).fit()


def test_a_negative_weight_is_refused() -> None:
    outcome, treated, design, weights = _data()
    bad = weights.copy()
    bad[0] = -1.0
    with pytest.raises(Exception, match="finite|negative"):
        ws.TreatmentEffectsPsmatch(outcome, treated, design, fweight=bad).fit()


def test_the_matching_still_runs_under_weights() -> None:
    """The weighted path must produce a usable match report, not just a number."""

    result = _fit(fweight=True)
    assert np.isfinite(float(result.ate))
    assert int(result.matches_min) >= 1


def test_from_variables_threads_the_weight() -> None:
    """The classmethod signature must accept the same option as the constructor."""

    outcome, treated, design, weights = _data()
    frame = pd.DataFrame(
        {"y": outcome, "t": treated, "x": design[:, 0], "w": weights}
    )
    weighted = ws.TreatmentEffectsPsmatch.from_variables(
        "y", "t", frame, covariates=["x"], fweight="w"
    ).fit()
    assert float(weighted.ate) == pytest.approx(0.45986913, abs=1e-7)
    assert int(weighted.nobs) == 395
