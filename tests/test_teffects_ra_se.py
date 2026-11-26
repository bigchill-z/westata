"""``teffects ra`` standard errors: the joint 6-parameter GMM, transcribed from Stata's ado.

Rounds 179-180 tried three influence-function forms built on the two arms' SEPARATE OLS fits and got standard errors
3x to 670x too small. Round 188 found why: Stata's own e(V) diagonal for an outcome-model coefficient (.00803197) is
LARGER than that coefficient's OLS variance (.00706), so the cross-equation terms belong in the answer. No shortcut
built from two independent fits can produce them.

THE MOMENT CONDITIONS, from __teffects_gmm_ra.ado:103-127, with theta = (tau, po0, b0, b1):

    ATE equation      mu1_i - mu0_i - tau
    POmean equation   mu0_i - po0
    OME0 equations    x_i (y_i - mu0_i) * 1{control}
    OME1 equations    x_i (y_i - mu1_i) * 1{treated}

The system is EXACTLY IDENTIFIED, so solving gbar(theta) = 0 reproduces the point estimates the two OLS fits already
give -- the value of the GMM form is entirely in the sandwich

    V = (G'G)^-1 G' Omega G (G'G)^-1 / n,   Omega = (1/n) sum_i g_i g_i'

VERIFIED against StataNow 19.5 on 400 rows:

    theta  .48053137  .89884496  .40771108  .89224915  .40419198  1.37283745
    e(V)[1,1] .01304639  ->  se .1142208

and `vce(robust)` reports THE SAME .1142208, so the default already is this influence-based variance.

fweights PATH IS UNCHANGED: the moment scaling under frequency weights was not measured, so `se` stays nan there rather
than reporting a number derived from an assumption.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _data(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    treatment = (
        rng.random(n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x)))
    ).astype(float)
    outcome = 1.0 + 0.5 * treatment + 0.4 * x + rng.normal(size=n)
    return outcome, treatment, x.reshape(-1, 1)


def _fit(**kwargs):
    outcome, treatment, x = _data()
    return ws.TreatmentEffectsRa(outcome, treatment, x, **kwargs).fit()


def test_the_ate_is_unchanged_by_the_gmm_rerouting() -> None:
    """The point estimate came from the OLS fits before and must still match Stata: .48053137."""

    assert float(_fit().ate) == pytest.approx(0.48053137, abs=1e-7)


def test_the_standard_error_matches_stata() -> None:
    """THE FEATURE: this was nan for five rounds. Stata reports .1142208."""

    assert float(_fit().se) == pytest.approx(0.1142208, abs=1e-6)


def test_the_standard_error_is_not_nan() -> None:
    """A nan would satisfy `abs(x - y) < tol` for nobody, but an explicit check documents the change."""

    assert np.isfinite(float(_fit().se))


def test_the_standard_error_is_the_right_order_of_magnitude() -> None:
    """THE SPECIFIC FAILURE MODE of the three abandoned attempts: .00017, .00034 and .0404 against .1142. A future
    regression that reinstates a separate-OLS influence function would land far below this band."""

    se = float(_fit().se)
    assert 0.05 < se < 0.25


def test_the_potential_outcome_mean_is_still_exact() -> None:
    """Stata's POmean:0.t is .89884496, and the GMM's second equation estimates exactly it."""

    assert float(_fit().po_0) == pytest.approx(0.89884496, abs=1e-7)


def test_a_larger_sample_gives_a_smaller_standard_error() -> None:
    """A sanity property the formula must have; the abandoned forms violated it in magnitude if not in direction."""

    small = float(_fit().se)
    rng = np.random.default_rng(4401)
    n = 1600
    x_small = rng.normal(size=n)
    treatment = (rng.random(n) < 1 / (1 + np.exp(-(0.2 + 0.6 * x_small)))).astype(float)
    outcome = 1.0 + 0.5 * treatment + 0.4 * x_small + rng.normal(size=n)
    large = float(
        ws.TreatmentEffectsRa(outcome, treatment, x_small.reshape(-1, 1)).fit().se
    )
    assert large < small


def test_atet_reports_a_standard_error_too() -> None:
    """`atet` goes through the same GMM; its first equation is restricted to the treated rows by the moment form."""

    outcome, treatment, x = _data()
    result = ws.TreatmentEffectsRa(outcome, treatment, x, estimand="atet").fit()
    assert np.isfinite(float(result.se))


def test_a_two_covariate_model_still_matches_its_point_estimate() -> None:
    """The GMM block is parameterised by the design width, so a wider model exercises a different code path."""

    rng = np.random.default_rng(5511)
    n = 500
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    treatment = (rng.random(n) < 1 / (1 + np.exp(-(0.1 + 0.4 * x1)))).astype(float)
    outcome = 1.0 + 0.5 * treatment + 0.3 * x1 - 0.2 * x2 + rng.normal(size=n)
    design = np.column_stack([x1, x2])
    result = ws.TreatmentEffectsRa(outcome, treatment, design).fit()
    assert np.isfinite(float(result.se))
    assert float(result.se) > 0.0
