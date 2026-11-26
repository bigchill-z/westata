"""``reghdfe`` with TWO absorbed dimensions: ``vce(robust)`` equals ``vce(unadjusted)`` in STATS too.

Four rounds went into this (147-150), and the outcome is a NEGATIVE result worth pinning: there was no defect.

THE TRAIL, because the wrong instinct here is attractive:

  147  the clustered standard error on a DID fixture was 7% below Stata's; the obvious small-sample factors were
       ruled out by measurement (their squared ratio did not match .8744588).
  148  ``fit(cov_type="HC1")`` and ``fit(cov_type="nonrobust")`` returned byte-identical standard errors, which looked
       like an accepted-and-ignored option; the fault was guessed to be in the DID subclass.
  149  the guess was refuted -- the BASE class reproduces it -- and the equality was traced to PyFixest returning the
       same matrix for ``hetero`` and ``HC1`` when two fixed effects are absorbed. The proposed fix was to apply
       (N-1)/(N-K) in westata rather than delegate.
  150  THE FIX WAS WRITTEN, AND THEN MEASURING STATS REFUTED IT.

MEASURED on StataNow 19.5 (30 units x 8 periods, ``y ~ d | id + t``):

    reghdfe y d, absorb(id t)                  se .10051076
    reghdfe y d, absorb(id t) vce(robust)      se .10051076   IDENTICAL

So Stata's own reghdfe reports the same standard error for the unadjusted and the robust VCE when two dimensions are
absorbed. PyFixest doing the same is faithful, and adding the factor would have made this package DISAGREE with Stata
while looking more correct.

WHY THE EQUALITY IS PLAUSIBLE: the absorbed parameters are in K, so (N-1)/(N-K) is a real adjustment, but the robust
sandwich also carries its own scaling; in the two-dimension case these land in the same place for this design. The
point for the record is not the derivation but that the REFERENCE was consulted before shipping the "correction".

WHAT IS PINNED HERE: that this package reproduces Stata's equality. A future change that made the two differ would be a
regression against the reference, not an improvement.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"se_both": 0.10051076}


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            treated = 1.0 if (unit <= units // 2 and period >= 5) else 0.0
            y = 1.0 + 0.5 * treated + effects[unit - 1] + rng.normal() * 0.4
            rows.append((unit, period, treated, y))
    return pd.DataFrame(rows, columns=["id", "t", "d", "y"])


def _se(cov_type: str, formula: str = "y ~ d | id + t") -> float:
    model = ws.RegressHighDimFixedEffects.from_formula(formula, _frame())
    return float(model.fit(cov_type=cov_type).bse["d"])


def test_the_two_dimension_case_matches_stata() -> None:
    """MEASURED: .10051076 for both VCEs in Stata's reghdfe."""

    assert _se("nonrobust") == pytest.approx(STATA["se_both"], abs=1e-8)


def test_robust_equals_unadjusted_with_two_absorbed_dimensions() -> None:
    """THE NEGATIVE RESULT. This looked like a broken option for two rounds; it is the reference behaviour."""

    assert _se("HC1") == pytest.approx(_se("nonrobust"), abs=0.0)


def test_ONE_absorbed_dimension_does_separate_the_two() -> None:
    """THE CONTRAST THAT MADE THE CASE LOOK SPECIAL: with a single fixed effect the two VCEs differ, which is why
    the equality with two dimensions invited a bug hunt."""

    assert abs(_se("HC1", "y ~ d | id") - _se("nonrobust", "y ~ d | id")) > 1e-4


def test_no_absorbed_dimension_also_separates_the_two() -> None:
    assert abs(_se("HC1", "y ~ d") - _se("nonrobust", "y ~ d")) > 1e-4


def test_the_did_subclass_behaves_the_same_as_the_base_class() -> None:
    """Round 148 guessed the DID subclass was at fault; round 149 refuted it. Both classes reproduce Stata, so this
    assertion keeps the refutation visible."""

    from westata.estimators.did import _PanelFEOLS

    frame = _frame()
    base = ws.RegressHighDimFixedEffects.from_formula("y ~ d | id + t", frame)
    subclass = _PanelFEOLS("y ~ d | id + t", frame)
    assert float(subclass.fit(cov_type="nonrobust").bse["d"]) == pytest.approx(
        float(base.fit(cov_type="nonrobust").bse["d"]), abs=0.0
    )


def test_the_point_estimate_is_unaffected_by_the_cov_type() -> None:
    """Both VCEs estimate the same coefficients, so a difference here would mean the covariance path leaked into
    the fit."""

    model = ws.RegressHighDimFixedEffects.from_formula("y ~ d | id + t", _frame())
    assert float(model.fit(cov_type="nonrobust").params["d"]) == pytest.approx(
        float(model.fit(cov_type="HC1").params["d"]), abs=0.0
    )
