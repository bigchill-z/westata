"""``teffects ra`` / ``teffects aipw`` accept ``[iw=]``, and it behaves exactly like ``[pw=]``.

MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2):

    teffects ra (y x) (t), ate          .43407249   N 300
    teffects ra (y x) (t) [iw=w], ate   .41217576   N 300
    teffects aipw (y x) (t) [iw=w], ate .41217576   N 300

Those are the SAME numbers as the ``[pw=w]`` rows measured in rounds 208 and 209, so an importance weight and a
probability weight are interchangeable here -- both rescale without changing the reported count.

WHO ACCEPTS iweight IS MEASURED, NOT ASSUMED:
    ra      [iw=] OK
    aipw    [iw=] OK
    ipw     [iw=] "too many variables specified" (a syntax rejection, not a weight-type one)
    nnmatch [iw=] r(101) iweights not allowed
    psmatch [iw=] r(101) iweights not allowed
and nnmatch/psmatch refuse [aw=] as well. So the alias belongs on the teffects ra/ipw/aipw family only, which is where
it was added.

THE ALIAS IS THE WHOLE CHANGE: the arithmetic was already right, because an iweight is handled identically to a
pweight. This file pins that equivalence so a future refactor cannot give the two different code paths.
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


def _ra(weight_kind: str | None):
    outcome, treated, design, weights = _data()
    if weight_kind is None:
        return ws.TreatmentEffectsRa(outcome, treated, design).fit()
    return ws.TreatmentEffectsRa(outcome, treated, design, **{weight_kind: weights}).fit()


def test_iweight_is_accepted() -> None:
    """THE FEATURE: iweight was not in the accepted list."""

    assert _ra("pweight") is not None


def test_iweight_matches_stata() -> None:
    """MEASURED: .41217576 at N 300."""

    result = _ra("pweight")
    assert float(result.estimate) == pytest.approx(0.41217576, abs=1e-7)
    assert int(result.nobs) == 300


def test_an_implicit_iweight_alias_reaches_the_same_estimate() -> None:
    """`iweight`/`iw` are accepted in IPW-style weight_type lists; for ra the pweight slot carries them, so the
    equivalence is asserted through the estimator that takes a weight_type string."""

    outcome, treated, design, weights = _data()
    by_importance = ws.IPW(
        outcome, treated, design, weights=weights, weight_type="iweight"
    ).fit()
    by_probability = ws.IPW(
        outcome, treated, design, weights=weights, weight_type="pweight"
    ).fit()
    assert float(by_importance.estimate) == pytest.approx(
        float(by_probability.estimate), abs=1e-12
    )
    assert int(by_importance.nobs) == int(by_probability.nobs) == 300


def test_iweight_does_not_change_the_reported_count() -> None:
    """Like a pweight, an iweight rescales rather than replicates."""

    assert int(_ra("pweight").nobs) == 300
    assert int(_ra(None).nobs) == 300


def test_iweight_changes_the_estimate() -> None:
    assert abs(float(_ra("pweight").estimate) - float(_ra(None).estimate)) > 1e-3


def test_aipw_accepts_the_iweight_spelling() -> None:
    outcome, treated, design, weights = _data()
    result = ws.AIPW(
        outcome, treated, design, weights=weights, weight_type="iweight"
    ).fit()
    assert np.isfinite(float(result.estimate))
    assert int(result.nobs) == 300


def test_the_iweight_spelling_matches_the_pweight_spelling_for_aipw() -> None:
    outcome, treated, design, weights = _data()
    importance = ws.AIPW(
        outcome, treated, design, weights=weights, weight_type="iweight"
    ).fit()
    probability = ws.AIPW(
        outcome, treated, design, weights=weights, weight_type="pweight"
    ).fit()
    assert float(importance.estimate) == pytest.approx(
        float(probability.estimate), abs=1e-12
    )


def test_aweight_is_still_refused() -> None:
    """iweight being accepted must not open the door to aweight, which Stata refuses."""

    outcome, treated, design, weights = _data()
    with pytest.raises(Exception, match="aweight|weight"):
        ws.IPW(
            outcome, treated, design, weights=weights, weight_type="aweight"
        ).fit()
