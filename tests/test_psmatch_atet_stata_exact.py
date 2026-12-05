"""Exact reproduction of Stata's ATET robust variance, both branches.

Pins the two root causes found in the A2 investigation:

  1. the repeated-matching term is  K_j^2 - K'_j  (K' = sum of SQUARED match weights), not
     K_j^2 - K_j. The two agree only when every match set is a singleton, i.e. only when the
     propensity score carries no ties -- which is why the defect was invisible on tie-free data
     and cost -3.4324% on nsw_dw;
  2. d(delta)/d(gamma) matches on RAW COVARIATE EUCLIDEAN distance, not Mahalanobis; using
     Mahalanobis flips the adjustment from -7542.74 to +2126 on nsw_dw.

Verified values (StataNow 19.5, `vce(robust, nn(2))`):

    nsw_dw   ATET 2639.8646   nocorrection 518447.22   default 510904.48
    seed200  ATET  295.4304   nocorrection  14100.9937  default   9434.6840
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

NSW = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(NSW).exists(), reason="nsw_dw.dta is not available"
)


@needs_nsw
def test_nsw_dw_reproduces_both_stata_branches_exactly():
    frame = pd.read_stata(NSW, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)

    plain = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)

    assert float(plain.atet) == pytest.approx(2639.864555, rel=1e-8)
    # Stata `nocorrection`
    assert float(plain.se) ** 2 == pytest.approx(518447.22, rel=1e-6)
    # Stata default (`AI robust` in the printed table)
    assert float(adjusted.se) ** 2 == pytest.approx(510904.48, rel=1e-6)
    assert plain.variance_matches_stata is True


def test_seed200_reproduces_both_stata_branches_exactly():
    rng = np.random.default_rng(200)
    n_t, n_c = 7, 13
    x1 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    x2 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    treat = np.concatenate([np.ones(n_t), np.zeros(n_c)])
    y = 10.0 * x1 + 5.0 * x2 + 300.0 * treat + rng.normal(scale=40.0, size=n_t + n_c)
    x = np.column_stack([x1, x2])

    plain = ws.teffects_psmatch(y, treat, x, estimand="atet", psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, treat, x, estimand="atet", psm_adjustment=True)

    assert float(plain.atet) == pytest.approx(295.4304, rel=1e-5)
    assert float(plain.se) ** 2 == pytest.approx(14100.9937, rel=1e-6)
    assert float(adjusted.se) ** 2 == pytest.approx(9434.6840, rel=1e-5)


def test_the_two_brackets_coincide_when_no_score_ties_exist():
    """K_j^2 - K_j == K_j^2 - K'_j exactly when every match set is a singleton."""
    k = np.array([1.0, 2.0, 0.0, 1.0])
    k_prime_singleton = np.array([1.0, 2.0, 0.0, 1.0])
    assert np.array_equal(k**2 - k, k**2 - k_prime_singleton)
    # with a tied set the squared weights differ from the plain count
    k_tied = np.array([0.5, 0.5])
    k_prime_tied = np.array([0.25, 0.25])
    assert not np.array_equal(k_tied**2 - k_tied, k_tied**2 - k_prime_tied)


def test_the_adjustment_is_a_real_subtraction_not_a_noop():
    rng = np.random.default_rng(7)
    n = 120
    x1 = rng.uniform(-2, 2, n)
    x2 = rng.uniform(-2, 2, n)
    index = 0.5 * x1 + rng.normal(scale=0.7, size=n)
    treat = (index > np.median(index)).astype(float)
    y = 1.0 + 0.4 * treat + 0.3 * x1 + rng.normal(size=n)
    x = np.column_stack([x1, x2])

    plain = ws.teffects_psmatch(y, treat, x, estimand="atet", psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, treat, x, estimand="atet", psm_adjustment=True)
    assert float(adjusted.se) ** 2 != pytest.approx(float(plain.se) ** 2, rel=1e-12)
    assert np.isfinite(float(adjusted.se))
    assert float(adjusted.se) > 0.0
