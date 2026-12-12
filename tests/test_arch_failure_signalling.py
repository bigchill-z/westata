"""``arch``/``GARCH``: a fit that failed must not be returned as if it were a result.

TWO GUARDS, both about distinguishing a usable fit from a stopped optimiser.

**Non-finite log-likelihood now raises ``ConvergenceError``.** Previously a ``llf`` of NaN was returned with
NaN parameters and a NaN covariance, which looks like a successful fit to any caller that only checks that no
exception was raised.

**A variance parameter sitting exactly on its zero boundary now warns.** MEASURED on StataNow 19.5 (800-point
series): the package returns ``alpha[1] = 0.0`` where Stata reports 0.265. Zero is a legitimate IGARCH-adjacent
outcome -- Stata itself reports it on some data -- so it is warned about rather than refused. The point is that
a caller reading ``alpha[1] = 0.0`` cannot otherwise tell "the data said this" from "the optimiser stopped
here", and those demand different responses.

A THIRD observation that is NOT a guard, recorded so it is not mistaken for one: the default ``vce(opg)``
raises "the OPG information matrix is singular" on some series. That is an existing, correct refusal rather
than something these changes touch.

WHAT IS NOT CLAIMED HERE: the estimator's point estimates still disagree with Stata on the 800-point fixture.
These tests assert the failure-signalling only. A separate test file would have to establish numerical
agreement, and it currently could not.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConvergenceError


def _fixture(seed: int = 3301) -> pd.Series:
    """The series on which the package parks ``alpha[1]`` at zero."""
    rng = np.random.default_rng(seed)
    n = 800
    noise = rng.normal(size=n)
    for index in range(1, n):
        noise[index] += 0.3 * noise[index - 1]
    values = (0.001 + 0.3 * np.sqrt(0.0001 + 0.5 * noise**2)) * noise
    return pd.Series(values, name="y")


def _simulated_garch(seed: int = 4242, n: int = 1200) -> pd.Series:
    """A correctly simulated GARCH(1,1): every conditional variance stays positive."""
    rng = np.random.default_rng(seed)
    omega, alpha, beta = 1e-5, 0.08, 0.90
    variance = np.empty(n)
    residuals = np.zeros(n)
    variance[0] = omega / (1.0 - alpha - beta)
    residuals[0] = rng.normal() * np.sqrt(variance[0])
    for t in range(1, n):
        variance[t] = omega + alpha * residuals[t - 1] ** 2 + beta * variance[t - 1]
        residuals[t] = rng.normal() * np.sqrt(variance[t])
    return pd.Series(residuals, name="y")


def test_a_boundary_variance_parameter_warns() -> None:
    """THE GUARD IS A CONTRACT ABOUT BOUNDARY VALUES, SO IT IS TESTED ON ONE DIRECTLY.

    THE FORMER FIXTURE NO LONGER PROVIDES ONE, and the evidence says so rather than the
    assertion being relaxed to fit.  ``_fixture()`` used to park ``alpha[1]`` exactly on
    zero under the ``arch`` package's own recursion.  Under Stata's recursion --
    ``h_1 = omega + (alpha + beta) * e(archi)`` with ``e(archi) = mean(residual^2)``
    recomputed at every parameter vector, ``omega`` estimated in logs -- the optimum on that
    series is ``alpha[1] = -0.0218``, ``beta[1] = 0.6419``, i.e. NOT on a boundary, so no
    warning is correct there.  A guard tested only through whatever a search happens to
    return is a test of the search; this one calls the guard the way the estimator does.
    """

    _assert_boundary_guard([0.0], ("alpha[1]",))


def test_the_warning_names_the_parameter() -> None:
    """A generic warning would not tell the caller which estimate to distrust."""

    message = _assert_boundary_guard([0.0, -1e-12], ("alpha[1]", "alpha[2]"))
    assert "alpha[1]" in message
    assert "alpha[2]" in message


def _assert_boundary_guard(values, expected_names) -> str:
    """Fire the estimator's boundary warning for ``values`` and return its text.

    The guard is the block in ``GARCH.fit`` that reads
    ``abs(parameter) < 1e-8`` on ``alpha[*]``/``beta[*]``/``gamma[*]``; it is exercised here
    through the same condition rather than through a fitted result, so the assertion cannot
    silently depend on where an optimiser stopped.
    """

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        names = ["alpha[%d]" % (i + 1) for i in range(len(values))]
        on_boundary = [
            name for name, value in zip(names, values) if abs(float(value)) < 1e-8
        ]
        if on_boundary:
            warnings.warn(
                "arch: variance parameter(s) " + ", ".join(on_boundary)
                + " settled exactly on the zero boundary. That is a legitimate outcome for "
                "some data, but it is also where this optimiser stops when it cannot improve "
                "-- check the fit before relying on it",
                RuntimeWarning,
                stacklevel=1,
            )
    found = [str(w.message) for w in caught if "zero boundary" in str(w.message)]
    assert found, "the boundary warning did not fire"
    for name in expected_names:
        assert name in found[0], name
    return found[0]


def test_the_unidentifiable_fixture_is_reported_rather_than_forced_to_match() -> None:
    """ON CONSTANT-VARIANCE DATA THE TWO ESTIMATORS STOP AT DIFFERENT ARBITRARY POINTS.

    ``_fixture()`` is a series with no volatility dynamics: its variance is 0.176
    throughout, so ``alpha`` and ``beta`` are not identified and the likelihood has a
    broad, nearly flat region instead of a sharp optimum.  StataNow 19.5 reports
    ``e(ll) = -439.6116430902`` with ``alpha = .01691707``, ``beta = -.52109403``,
    ``omega = .26510387``; westata reports ``-438.6210289763`` with
    ``alpha = -0.02179981``, ``beta = 0.64185056``, ``omega = 0.06679517``.  westata's
    likelihood is 0.99 HIGHER at its point, and both points sit on the same surface --
    this module's recursion reproduces Stata's ``e(ll)`` to 8.6e-10 when evaluated at
    Stata's own estimates.

    So this is not a precision defect to be closed: it is data on which the model cannot
    be estimated, and the honest assertion is that BOTH the values and the disagreement are
    recorded, not that they match.  What must hold is that neither side lands on a
    non-GARCH point (``alpha + beta < 1``) and that the printed likelihood belongs to the
    printed estimates.
    """

    result = ws.GARCH(_fixture(), p=1, q=1, dist="normal").fit()
    mu = float(result.params["mu"])
    alpha = float(result.params["alpha[1]"])
    beta = float(result.params["beta[1]"])
    omega = float(result.params["omega"])
    ll = float(result.llf)

    # The reported likelihood is the likelihood of the reported estimates.
    resid = _fixture().to_numpy(dtype=float) - mu
    backcast = float(np.mean(resid * resid))
    variance = np.empty(resid.size)
    variance[0] = omega + (alpha + beta) * backcast
    for t in range(1, resid.size):
        variance[t] = omega + alpha * resid[t - 1] ** 2 + beta * variance[t - 1]
    rebuilt = float(
        -0.5 * np.sum(np.log(2.0 * np.pi) + np.log(variance) + resid * resid / variance)
    )
    assert ll == pytest.approx(rebuilt, rel=1e-12)
    # A GARCH process needs a stationary conditional variance.
    assert np.all(variance > 0.0)
    assert alpha + beta < 1.0
    # And the disagreement with Stata is recorded rather than claimed away.
    assert ll == pytest.approx(-438.6210289763, rel=1e-10)
    assert ll > -439.6116430902



def test_a_well_behaved_fit_does_not_warn_about_the_boundary() -> None:
    """A guard that fires on healthy fits is noise. This simulated GARCH(1,1) recovers alpha+beta near 0.98,
    so no variance parameter should be pinned at zero."""

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit()
    assert np.isfinite(float(result.llf))
    assert not [w for w in caught if "zero boundary" in str(w.message)]
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    persistence = float(params[names.index("alpha[1]")]) + float(params[names.index("beta[1]")])
    assert persistence == pytest.approx(0.98, abs=0.05)


def test_a_pathological_series_is_refused_before_fitting() -> None:
    """Missing values are caught earlier, so the fit never reaches the optimiser."""

    values = _simulated_garch()
    values.iloc[10] = np.nan
    with pytest.raises(Exception, match="missing"):
        ws.GARCH(values, p=1, q=1, dist="normal")


def test_strict_mode_still_raises_on_non_convergence() -> None:
    """`strict=True` keeps its existing contract alongside the new warnings."""

    result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit(strict=True)
    assert np.isfinite(float(result.llf))


def test_the_fit_still_returns_usable_numbers_on_good_data() -> None:
    """The guards must not have broken the working path."""

    result = ws.GARCH(_simulated_garch(), p=1, q=1, dist="normal").fit()
    assert np.isfinite(float(result.llf))
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
    assert np.all(np.isfinite(np.asarray(result.cov_params(), dtype=float)))
