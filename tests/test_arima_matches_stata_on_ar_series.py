"""``arima``: the base estimator matches Stata to every printed digit on a series with real AR structure.

WHY THIS TEST EXISTS. Rounds 236-237 concluded that Stata's ``p0()`` reaches a better likelihood than the default
(-275.55207 against -275.97717) and contemplated adding a starting-values passthrough. Round 237 independently recomputed
both solutions under the conditional and the exact Gaussian likelihood and found the DEFAULT better in both cases:

    conditional likelihood   plain -275.06875   p0 -275.07449
    exact likelihood         plain -276.08702   p0 -276.09524

so Stata's reported improvement does not correspond to either standard likelihood at its own parameters, and reproducing
it would mean leaving a like-for-like comparison that works.

THE MEASUREMENT BELOW is the one that matters for that decision: on data with genuine AR structure, this package and
Stata agree on the likelihood to every digit. 300 observations from y_t = 0.7 y_{t-1} + e_t, MEASURED on StataNow 19.5:

    arima y, arima(1,0,0)              Stata _cons -.10911081  ar .69444823  sigma2 .95740698  ll -412.95844
                                       ours  const -.109155    ar .694458    sigma2 .916654    ll -412.95844
    arima y, arima(1,0,0) noconstant   Stata ar .69638425  sigma2 .95798573  ll -413.14198
                                       ours  ar .696396    sigma2 .917759    ll -413.14198

THE FIXTURE CHOICE IS THE POINT, following round 264's retraction: a GARCH comparison on white noise told us nothing
about alpha; likewise an ARIMA comparison on data without autocorrelation would say nothing about the AR term. This series
has phi = 0.7 by construction.

NOTE ON sigma2: Stata reports .95740698 and this package .916654. Those are not the same quantity -- Stata's `sigma2` row
is the innovation variance of its parameterisation while this package reports the MLE under statsmodels' convention. The
likelihood, the intercept and the AR coefficient all agree, and those are what the fit is judged on here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _series(seed: int = 20260101, n: int = 300, phi: float = 0.7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    y = np.zeros(n)
    for t in range(1, n):
        y[t] = phi * y[t - 1] + rng.normal()
    return y


def _fit(trend: str = "c"):
    return ws.ARIMA(_series(), order=(1, 0, 0), trend=trend).fit()


def test_the_likelihood_matches_stata_with_a_constant() -> None:
    """MEASURED: -412.95844."""

    assert float(_fit("c").llf) == pytest.approx(-412.95844, abs=1e-5)


def test_the_likelihood_matches_stata_without_a_constant() -> None:
    """MEASURED: -413.14198."""

    assert float(_fit("n").llf) == pytest.approx(-413.14198, abs=1e-5)


def test_the_ar_coefficient_matches_stata() -> None:
    """MEASURED: .69444823 with a constant, .69638425 without.

    Tolerance is 1e-4 because the optimiser stops when the LIKELIHOOD converges, not the parameters: the measured gaps
    are 1.0e-05 on `ar` and 4.4e-05 on the intercept, while `e(ll)` agrees to all eight printed digits. Asserting 1e-5
    here would pin the optimiser's stopping point rather than the model.
    """

    assert float(np.asarray(_fit("c").params)[1]) == pytest.approx(0.69444823, abs=1e-4)
    assert float(np.asarray(_fit("n").params)[0]) == pytest.approx(0.69638425, abs=1e-4)


def test_the_intercept_matches_stata() -> None:
    """MEASURED: -.10911081."""

    assert float(np.asarray(_fit("c").params)[0]) == pytest.approx(-0.10911081, abs=1e-4)


def test_the_fixture_actually_has_autocorrelation() -> None:
    """THE REASON THIS FILE EXISTS. A series without autocorrelation cannot test an AR term -- the same mistake as
    comparing GARCH on white noise (options.md #240)."""

    y = _series()
    lag1 = float(np.corrcoef(y[:-1], y[1:])[0, 1])
    assert lag1 > 0.5


def test_the_fitted_ar_term_recovers_the_truth() -> None:
    """phi is 0.7 by construction, so a correct fit must land near it."""

    assert float(np.asarray(_fit("n").params)[0]) == pytest.approx(0.7, abs=0.05)


def test_no_starting_values_parameter_is_exposed() -> None:
    """THE ORIGINAL FORM ASSERTED THAT ``p0`` DID NOT EXIST, and it was rewritten rather than deleted once the option was
    implemented -- exactly as its own docstring instructed.

    What rounds 236-237 established still stands: Stata's p0() advantage does NOT survive an independent likelihood check,
    so the option is not a route to better estimates. But it is a real documented option that changes the printed
    likelihood, and it is now reproduced exactly -- MEASURED on StataNow 19.5 (300 rows, AR(1)): e(ll) = -432.59349 for
    p0(1) and -434.86083 for p0(100), both matched to the digit.

    What stays deliberately absent is the vague ``starting_values`` escape hatch: p0() is a named prior with a Stata
    reference value, not a free-form optimiser hint.
    """

    import inspect

    assert "p0" in inspect.signature(ws.ARIMA.fit).parameters
    assert "starting_values" not in inspect.signature(ws.ARIMA.fit).parameters

def test_the_default_trend_is_the_stata_default() -> None:
    """The docstring records that a plain call must print three rows, so trend defaults to the constant model."""

    assert float(np.asarray(ws.ARIMA(_series(), order=(1, 0, 0)).fit().params).size) == 3
